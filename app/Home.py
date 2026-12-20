"""Streamlit entry point: `make app` (or `streamlit run app/Home.py`)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import streamlit as st  # noqa: E402

import ui  # noqa: E402
from common import RESULTS_DIR, peek  # noqa: E402

ui.setup_page("Overview")
ui.hero(
    "Signal or noise? Homopolymer artifacts in the cancer panel",
    "Ion Torrent misreads long runs of one base, so real indels and sequencer noise look alike. "
    "This workspace measures that noise across the cohort and tells them apart.",
    kicker="Winter Omics · targeted panel QC",
)

hps = peek("homopolymers")
counts = peek("per_sample_counts")
variants = peek("variants_classified")

if hps is None and counts is None and variants is None:
    st.info(f"No results in `{RESULTS_DIR}/` yet. Run the pipeline first: `make pipeline`.")
else:
    n_tumor = n_blood = 0
    if counts is not None:
        per = counts[["sample", "cohort"]].drop_duplicates()["cohort"].value_counts()
        n_tumor, n_blood = int(per.get("tumor", 0)), int(per.get("blood", 0))
    somatic = noise = 0
    if variants is not None:
        vc = variants["classification"].value_counts()
        somatic, noise = int(vc.get("somatic", 0)), int(vc.get("noise", 0))
    ui.kpis([
        ("Homopolymers", ui.fmt_int(len(hps)) if hps is not None else "–", "runs of 4+ bases in the panel"),
        ("Samples", ui.fmt_int(n_tumor + n_blood), f"{n_tumor} tumor · {n_blood} blood"),
        ("Variants called", ui.fmt_int(len(variants)) if variants is not None else "–",
         "non-reference run lengths"),
        ("Filtered as noise", ui.fmt_int(noise), "explained by cohort background"),
        ("Somatic candidates", ui.fmt_int(somatic), "above background; 1 reviewed by hand"),
    ])

ui.section("Explore the analysis", "Four steps from the panel to a call, plus the ML bonus.")
CARDS = [
    ("pages/1_Homopolymers.py", "🧬", "01", "Homopolymers",
     "Every run of 4+ identical bases in the panel, by gene, base and length."),
    ("pages/2_Instability.py", "📈", "02", "Instability",
     "Which runs the sequencer reads least consistently across samples."),
    ("pages/3_Variant_explorer.py", "🔬", "03", "Variant explorer",
     "Read-length histogram for one homopolymer in the samples you pick."),
    ("pages/4_Classification.py", "🧪", "04", "Classification",
     "Each variant labelled noise, germline or somatic, with the reason."),
    ("pages/5_ML_noise_model.py", "🤖", "ML", "Noise model",
     "Which sequence context makes homopolymer noise worse, beyond length."),
]
cols = st.columns(len(CARDS))
for col, (page, icon, step, title, text) in zip(cols, CARDS):
    with col:
        st.markdown(
            f'<div class="wo-card"><div class="ic">{icon}</div><div class="wo-step">{step}</div>'
            f"<h4>{title}</h4><p>{text}</p></div>",
            unsafe_allow_html=True,
        )
        st.page_link(page, label=f"Open {title}", icon=":material/arrow_forward:")

ui.section("How a call is made")
st.markdown(
    "1. **Count**: for each sample and homopolymer, how many reads show the reference length, "
    "one base shorter, one longer, and so on.\n"
    "2. **Background**: the same site in the other samples of the cohort gives the noise level the "
    "sequencer produces there.\n"
    "3. **Test**: a beta-binomial test asks whether a sample has more reads at that length than the "
    "background explains.\n"
    "4. **Label**: noise, germline (≈50 % or ≈100 % in blood and tumor), somatic (5 % up to the germline window, above "
    "background, in tumor; one blood call set by review) or low confidence, annotated with gnomAD, dbSNP, ClinVar and COSMIC."
)
