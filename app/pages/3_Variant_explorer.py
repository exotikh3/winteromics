import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

import ui  # noqa: E402
from common import load, peek  # noqa: E402

ui.setup_page("Variant explorer")
ui.hero("Variant explorer",
        "Read-length histogram at one homopolymer: the reference length in the middle, "
        "shorter reads to the left, longer to the right.",
        kicker="Step 03 · one site, many samples")
counts = load("per_sample_counts")
if counts is not None and not counts.empty:
    hps = peek("homopolymers")
    with st.container(border=True):
        c1, c2 = st.columns([1, 2])
        hp_id = c1.selectbox("Homopolymer", sorted(counts["hp_id"].unique()))
        site = counts[counts["hp_id"] == hp_id]
        samples = c2.multiselect("Samples", sorted(site["sample"].unique()), placeholder="All samples")
    if samples:
        site = site[site["sample"].isin(samples)]

    info = hps[hps["hp_id"] == hp_id].iloc[0] if hps is not None and (hps["hp_id"] == hp_id).any() else None
    if info is not None:
        gene, base, length = str(info["gene"]), str(info["base"]), int(info["length"])
        locus = f"{info['chrom']}:{int(info['start']):,}"
        color = ui.BASE_COLORS.get(base, ui.INK)
        seq = (f'<span style="color:{ui.MUTED}">{info["left_context"][-8:]}</span>'
               f'<b style="color:{color}">{base * length}</b>'
               f'<span style="color:{ui.MUTED}">{info["right_context"][:8]}</span>')
        st.markdown(
            ui.pill(gene, ui.TEAL) + ui.pill(locus, ui.INDIGO) + ui.pill(f"{length}× {base}", color)
            + f'<div style="font-family:JetBrains Mono,monospace;font-size:1.15rem;letter-spacing:.12em;'
            f'margin:.3rem 0 1rem">{seq}</div>',
            unsafe_allow_html=True,
        )

    ref = site[site["delta"] == 0]
    ui.kpis([
        ("Samples", ui.fmt_int(site["sample"].nunique()), "at this site"),
        ("Median depth", ui.fmt_int(site.drop_duplicates("sample")["depth"].median()), "informative reads"),
        ("Reads at reference length", f"{ref['fraction'].median():.1%}" if len(ref) else "–", "median over samples"),
        ("Most common error", f"{site[site['delta'] != 0].groupby('delta')['reads'].sum().idxmax():+d} bp"
         if (site["delta"] != 0).any() else "–", "length change"),
    ])

    log = st.toggle("Log scale", value=True)
    labels = {"delta": "observed − reference length (bp)", "fraction": "share of reads"}
    if samples:  # a few samples picked: one bar per sample
        fig = px.bar(site, x="delta", y="fraction", color="sample", barmode="group",
                     hover_data=["cohort", "reads", "depth"], labels=labels)
    else:  # whole cohort: spread of each length across samples, tumor vs blood
        fig = px.box(site, x="delta", y="fraction", color="cohort", points="all",
                     color_discrete_map=ui.COHORT_COLORS, hover_data=["sample", "reads", "depth"],
                     labels=labels)
        fig.update_traces(marker=dict(size=5, opacity=0.6), jitter=0.4)
    fig.update_xaxes(dtick=1)
    fig.update_yaxes(tickformat=".1%" if log else ".0%", type="log" if log else "linear")
    st.plotly_chart(ui.style(fig, 440, "Run-length histogram"), width="stretch")

    ui.section("Counts")
    st.dataframe(site, width="stretch", hide_index=True, height=380,
                 column_config={"fraction": st.column_config.ProgressColumn(
                     "fraction", format="percent", min_value=0.0, max_value=1.0)})
    # TODO (optional): BAM upload -> run counting.count_sample on the fly for one new sample
