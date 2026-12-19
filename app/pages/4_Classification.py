import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

import ui  # noqa: E402
from common import load  # noqa: E402

ui.setup_page("Classification")
ui.hero("Variant classification",
        "Every non-reference run length, labelled as sequencing noise, germline or somatic, "
        "with the evidence behind the call.",
        kicker="Step 04 · calls")
df = load("variants_classified")
if df is not None:
    all_classes = [c for c in ui.CLASS_COLORS if c in set(df["classification"])] + \
        sorted(set(df["classification"]) - set(ui.CLASS_COLORS))
    with st.container(border=True):
        c1, c2 = st.columns([3, 1])
        classes = c1.pills("Class", all_classes, selection_mode="multi", default=all_classes,
                           format_func=lambda c: ui.CLASS_LABELS.get(c, c)) or []
        cohorts = c2.multiselect("Cohort", sorted(df["cohort"].unique()), placeholder="All cohorts")
    view = df[df["classification"].isin(classes)]
    if cohorts:
        view = view[view["cohort"].isin(cohorts)]

    vc = view["classification"].value_counts()
    ui.kpis([(ui.CLASS_LABELS.get(c, c), ui.fmt_int(vc.get(c, 0)),
              f"{vc.get(c, 0) / max(len(view), 1):.0%} of calls") for c in all_classes if c in classes],
            accents=[ui.CLASS_COLORS.get(c, ui.TEAL) for c in all_classes if c in classes])

    c1, c2 = st.columns([2, 3])
    with c1:
        pie = vc.rename_axis("classification").reset_index(name="calls")
        pie["label"] = pie["classification"].map(lambda c: ui.CLASS_LABELS.get(c, c))
        fig = px.pie(pie, names="label", values="calls", hole=0.62, color="classification",
                     color_discrete_map=ui.CLASS_COLORS)
        fig.update_traces(textinfo="percent", textposition="outside", sort=False)
        fig.update_layout(legend=dict(orientation="h", y=-0.1),
                          annotations=[dict(text=f"<b>{ui.fmt_int(len(view))}</b><br>calls",
                                            showarrow=False, font=dict(size=18))])
        st.plotly_chart(ui.style(fig, 400, "Share of calls"), width="stretch")
    with c2:
        sc = view.assign(bg=view["cohort_background_vaf"].clip(lower=1e-4), v=view["vaf"].clip(lower=1e-4))
        fig = px.scatter(sc, x="bg", y="v", color="classification", color_discrete_map=ui.CLASS_COLORS,
                         log_x=True, log_y=True, opacity=0.75,
                         hover_data=["sample", "hp_id", "gene", "delta", "reads", "depth", "reason"],
                         labels={"bg": "cohort background VAF", "v": "sample VAF"})
        lo, hi = 1e-4, 1.0
        fig.add_shape(type="line", x0=lo, y0=lo, x1=hi, y1=hi, line=dict(color=ui.MUTED, dash="dot", width=1))
        fig.update_traces(marker=dict(size=7, line=dict(width=0)))
        fig.update_xaxes(dtick=1, tickformat=".1%")
        fig.update_yaxes(dtick=1, tickformat=".1%")
        fig.update_layout(showlegend=False)
        st.plotly_chart(ui.style(fig, 400, "Sample VAF vs cohort background"), width="stretch")

    ui.section("VAF distribution",
               "How often each share of variant reads (VAF) is seen, over every sample x site x "
               "length; each class is drawn from zero. Noise piles up at a few percent, somatic calls "
               "sit clearly above it, "
               "heterozygous germline variants sit around 50%. Higher VAFs are left out: "
               "the cohort has none apart from noise at very long runs.")
    hist_colors = {ui.CLASS_LABELS[c]: ui.CLASS_COLORS[c]
                   for c in ("noise", "somatic", "germline_het", "low_confidence")}
    hv = view[(view["classification"] != "low_depth") & (view["vaf"] <= 0.52)]  # 50% germline het stays in
    hv = hv.assign(vaf_pct=hv["vaf"] * 100,
                   group=hv["classification"].map(lambda c: ui.CLASS_LABELS.get(c, c)))
    c1, c2 = st.columns([1, 3])
    log_y = c1.toggle("Log scale (count)", value=True,
                      help="Noise outnumbers real variants ~1000:1; the log scale keeps both visible.")
    fig = px.histogram(hv, x="vaf_pct", color="group", barmode="overlay", opacity=0.9,
                       color_discrete_map=hist_colors,
                       category_orders={"group": [g for g in hist_colors if g in set(hv["group"])]},
                       labels={"vaf_pct": "variant reads at the site, % (VAF)", "group": ""},
                       log_y=log_y)
    fig.update_traces(xbins=dict(start=0, end=52, size=1), marker_line_width=0)
    fig.update_xaxes(range=[0, 52], dtick=5, ticksuffix="%")
    fig.update_yaxes(title="occurrences (sample x site x length)")
    fig.update_layout(bargap=0.05, legend=dict(orientation="h", y=1.08))
    st.plotly_chart(ui.style(fig, 420, "Distribution of variant read share"), width="stretch")

    ui.section("Calls", "The reason column says why each call got its label.")
    st.dataframe(
        view, width="stretch", hide_index=True, height=460,
        column_order=["sample", "cohort", "gene", "hp_id", "delta", "classification", "vaf",
                      "cohort_background_vaf", "q_value", "reason"]
        + [c for c in view.columns if c not in {"sample", "cohort", "gene", "hp_id", "delta", "classification",
                                                 "vaf", "cohort_background_vaf", "q_value", "reason"}],
        column_config={
            "vaf": st.column_config.ProgressColumn("vaf", format="percent", min_value=0.0, max_value=1.0),
            "cohort_background_vaf": st.column_config.NumberColumn("background", format="percent"),
            "q_value": st.column_config.NumberColumn(format="%.2e"),
            "p_value": st.column_config.NumberColumn(format="%.2e"),
            "reason": st.column_config.TextColumn(width="large"),
        },
    )
    st.download_button("Download CSV", view.to_csv(index=False), "variants_classified.csv",
                       icon=":material/download:", type="primary")
