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

    def donut(counts, title, center):
        """Counts and shares go in the legend; only slices of 5%+ get a label on the ring."""
        d = counts.rename_axis("classification").reset_index(name="calls")
        total = d["calls"].sum()
        share = d["calls"] / total

        def pct(x):
            return f"{x:.1%}" if x >= 0.001 else f"{x * 100:.3f}%"

        d["label"] = [f"{ui.CLASS_LABELS.get(c, c)}: {ui.fmt_int(n)} ({pct(x)})"
                      for c, n, x in zip(d["classification"], d["calls"], share)]
        colors = {lab: ui.CLASS_COLORS.get(c, ui.TEAL) for lab, c in zip(d["label"], d["classification"])}
        fig = px.pie(d, names="label", values="calls", hole=0.62, color="label",
                     color_discrete_map=colors)
        fig.update_traces(text=[f"{x:.0%}" if x >= 0.05 else "" for x in share],
                          textinfo="text", textposition="inside", insidetextorientation="horizontal",
                          textfont=dict(color="white", size=13), sort=False,
                          hovertemplate="%{label}<extra></extra>",
                          marker=dict(line=dict(color="white", width=2)))
        fig.update_layout(legend=dict(orientation="v", x=0, y=-0.05, yanchor="top", font=dict(size=13)),
                          annotations=[dict(text=center, showarrow=False, font=dict(size=18))])
        return ui.style(fig, 470, title).update_layout(margin=dict(l=16, r=16, t=60, b=150))

    ui.section("Share of calls",
               "Noise and low-depth sites are 99.95% of all variants, so the real calls get their own "
               "chart on the right.")
    c1, c2 = st.columns(2)
    with c1:
        st.plotly_chart(donut(vc, "All variants", f"<b>{ui.fmt_int(len(view))}</b><br>variants"),
                        width="stretch")
    real = vc.drop(["noise", "low_depth"], errors="ignore")
    with c2:
        if real.empty:
            st.info("No calls other than noise with the current filters.")
        else:
            st.plotly_chart(donut(real, "Not noise", f"<b>{int(real.sum())}</b><br>calls"),
                            width="stretch")

    calls = view[~view["classification"].isin(["noise", "low_depth"])]
    if not calls.empty:
        ui.section("Calls by VAF",
                   "Every call above noise on one VAF axis, coloured by class. The only line is the "
                   "lower noise boundary; there is no hard cut between somatic and germline.")
        noise_floor = 0.05
        strip = calls.assign(
            label=calls["sample"] + " · " + calls["gene"].fillna("?") + " "
            + calls["base"] + calls["length"].astype(str) + " "
            + calls["delta"].map(lambda d: f"{d:+d}"),
            cls=calls["classification"].map(lambda c: ui.CLASS_LABELS.get(c, c)),
        ).sort_values("vaf")
        fig = px.scatter(strip, x="vaf", y="label", color="cls",
                         color_discrete_map={ui.CLASS_LABELS.get(c, c): col
                                             for c, col in ui.CLASS_COLORS.items()},
                         hover_data=["cohort", "reads", "depth", "cohort_background_vaf", "reason"],
                         labels={"vaf": "VAF", "label": "", "cls": "Class"})
        fig.update_traces(marker=dict(size=11, line=dict(width=1, color="white")))
        fig.add_vrect(x0=0, x1=noise_floor, fillcolor=ui.CLASS_COLORS["noise"], opacity=0.18,
                      line_width=0)
        fig.add_vline(x=noise_floor, line=dict(color=ui.MUTED, dash="dot", width=1.5),
                      annotation_text="noise boundary 5%", annotation_position="top")
        fig.update_xaxes(range=[0, max(0.6, float(strip["vaf"].max()) + 0.03)], tickformat=".0%",
                         dtick=0.05)
        fig.update_layout(legend=dict(orientation="h", y=-0.12))
        st.plotly_chart(ui.style(fig, 140 + 24 * len(strip)), width="stretch")

    with st.container():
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
