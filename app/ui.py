"""Look and feel shared by every page: page setup, hero banner, KPI cards, chart styling.

Pages call `setup_page()` first, then build with `hero()`, `kpis()`, `section()` and
`style()` for Plotly figures. Colours for bases and classes live here so every chart
agrees on them.
"""
from __future__ import annotations

import html
from pathlib import Path

import plotly.graph_objects as go
import plotly.io as pio
import streamlit as st

ASSETS = Path(__file__).resolve().parent / "assets"

# Brand palette
TEAL, INDIGO, NAVY, INK, MUTED = "#0d9488", "#6366f1", "#0b2a3f", "#0f2537", "#5b7083"
GRID = "#e3ebf0"

# Conventional nucleotide colours (as in genome browsers / Sanger traces)
BASE_COLORS = {"A": "#16a34a", "C": "#2563eb", "G": "#f59e0b", "T": "#dc2626"}

CLASS_COLORS = {
    "noise": "#94a3b8",
    "germline_het": "#3b82f6",
    "germline_hom": "#1e3a8a",
    "somatic": "#db2777",
    "low_confidence": "#f59e0b",
    "low_depth": "#cbd5e1",
}
CLASS_LABELS = {
    "noise": "Sequencing noise",
    "germline_het": "Germline (het)",
    "germline_hom": "Germline (hom)",
    "somatic": "Somatic",
    "low_confidence": "Low confidence",
    "low_depth": "Low depth",
}
COHORT_COLORS = {"tumor": "#db2777", "blood": "#0d9488", "all": "#6366f1"}

# Sequential scale for "how noisy": pale mint -> teal -> indigo -> deep violet
NOISE_SCALE = ["#f0fdfa", "#99f6e4", "#2dd4bf", "#0d9488", "#4f46e5", "#3b0764"]

FONT = "Inter, 'Segoe UI', system-ui, sans-serif"

pio.templates["winteromics"] = go.layout.Template(
    layout=dict(
        font=dict(family=FONT, color=INK, size=13),
        colorway=[TEAL, INDIGO, "#db2777", "#f59e0b", "#0ea5e9", "#16a34a", "#8b5cf6", "#64748b"],
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        margin=dict(l=10, r=10, t=40, b=10),
        xaxis=dict(gridcolor=GRID, zerolinecolor=GRID, linecolor=GRID, ticks=""),
        yaxis=dict(gridcolor=GRID, zerolinecolor=GRID, linecolor=GRID, ticks=""),
        legend=dict(bgcolor="rgba(0,0,0,0)", title_font=dict(color=MUTED), orientation="h",
                    yanchor="bottom", y=1.0, xanchor="right", x=1.0),
        hoverlabel=dict(font=dict(family=FONT), bgcolor="white", bordercolor=GRID),
        bargap=0.25,
        colorscale=dict(sequential=NOISE_SCALE),
    )
)
pio.templates.default = "plotly_white+winteromics"

_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;600&display=swap');

html, body, [class*="css"], .stMarkdown, .stText, button, input, textarea, select {
  font-family: Inter, 'Segoe UI', system-ui, sans-serif;
}
code, pre, .stCode { font-family: 'JetBrains Mono', ui-monospace, monospace !important; }
.block-container { padding-top: 2.2rem; padding-bottom: 4rem; max-width: 1320px; }
h1, h2, h3 { letter-spacing: -0.02em; color: #0f2537; }
h3 { font-weight: 700; }

/* Sidebar */
section[data-testid="stSidebar"] {
  background: linear-gradient(180deg, #0b2a3f 0%, #0d3b4f 55%, #11475a 100%);
}
section[data-testid="stSidebar"] * { color: #d7eef0; }
section[data-testid="stSidebar"] a[data-testid="stSidebarNavLink"] { border-radius: 10px; }
section[data-testid="stSidebar"] a[data-testid="stSidebarNavLink"]:hover { background: rgba(45, 212, 191, .12); }
section[data-testid="stSidebar"] a[aria-current="page"] {
  background: rgba(45, 212, 191, .20) !important; box-shadow: inset 3px 0 0 #2dd4bf;
}
section[data-testid="stSidebar"] [data-testid="stLogo"] { height: 2.6rem; }
.wo-side-foot { font-size: .78rem; opacity: .7; line-height: 1.5; margin-top: .5rem; }

/* Hero banner */
.wo-hero {
  position: relative; overflow: hidden; border-radius: 22px; padding: 34px 40px 30px;
  margin-bottom: 1.6rem; color: #e6fffb;
  background:
    radial-gradient(1200px 300px at 85% -10%, rgba(99, 102, 241, .55), transparent 60%),
    radial-gradient(700px 260px at 0% 120%, rgba(45, 212, 191, .45), transparent 60%),
    linear-gradient(120deg, #0b2a3f 0%, #0f3d52 50%, #1e2a5a 100%);
  box-shadow: 0 18px 40px -20px rgba(11, 42, 63, .55);
}
.wo-hero .wo-kicker {
  display: inline-flex; gap: .5rem; align-items: center; font-size: .74rem; font-weight: 600;
  letter-spacing: .14em; text-transform: uppercase; color: #5eead4;
  background: rgba(45, 212, 191, .12); border: 1px solid rgba(94, 234, 212, .35);
  padding: .28rem .7rem; border-radius: 999px;
}
.wo-hero h1 {
  color: #fff; font-size: 2.15rem; font-weight: 800; margin: .7rem 0 .35rem; line-height: 1.15;
  max-width: min(760px, calc(100% - 300px)); padding: 0;
}
.wo-hero p { color: #b8d8de; font-size: 1.02rem; max-width: min(720px, calc(100% - 300px)); margin: 0; }
.wo-hero svg.wo-helix { position: absolute; right: 26px; top: 50%; transform: translateY(-50%); opacity: .9; }
@media (max-width: 1000px) { .wo-hero svg.wo-helix { display: none; } .wo-hero h1, .wo-hero p { max-width: 100%; } }

/* KPI cards */
.wo-kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 14px; margin: .2rem 0 1.4rem; }
.wo-kpi {
  background: #fff; border: 1px solid #e3ebf0; border-radius: 16px; padding: 16px 18px 14px;
  box-shadow: 0 1px 2px rgba(15, 37, 55, .04), 0 8px 24px -18px rgba(15, 37, 55, .25);
  position: relative; overflow: hidden;
}
.wo-kpi::before { content: ""; position: absolute; inset: 0 auto 0 0; width: 4px; background: var(--accent, #0d9488); }
.wo-kpi .lbl { font-size: .74rem; font-weight: 600; letter-spacing: .08em; text-transform: uppercase; color: #5b7083; }
.wo-kpi .val { font-size: 1.85rem; font-weight: 800; color: #0f2537; margin-top: .2rem; font-variant-numeric: tabular-nums; }
.wo-kpi .hint { font-size: .8rem; color: #7a8d9c; margin-top: .1rem; }

/* Section titles */
.wo-section { display: flex; align-items: baseline; gap: .7rem; margin: 1.6rem 0 .5rem; }
.wo-section h3 { margin: 0; padding: 0; font-size: 1.2rem; }
.wo-section .dot { width: 9px; height: 9px; border-radius: 3px; background: linear-gradient(135deg, #14b8a6, #6366f1); transform: translateY(-2px); }
.wo-section-cap { color: #5b7083; font-size: .9rem; margin: -.2rem 0 .7rem; }

/* Feature cards on Home */
.wo-card {
  background: #fff; border: 1px solid #e3ebf0; border-radius: 18px; padding: 20px 20px 8px; height: 100%;
  box-shadow: 0 8px 24px -20px rgba(15, 37, 55, .35); transition: transform .15s, box-shadow .15s;
}
.wo-card:hover { transform: translateY(-2px); box-shadow: 0 14px 30px -18px rgba(13, 148, 136, .45); }
.wo-card .ic {
  width: 40px; height: 40px; border-radius: 12px; display: grid; place-items: center; font-size: 1.2rem;
  background: linear-gradient(135deg, rgba(20, 184, 166, .15), rgba(99, 102, 241, .15)); margin-bottom: .7rem;
}
.wo-card h4 { margin: 0 0 .3rem; font-size: 1.02rem; color: #0f2537; padding: 0; }
.wo-card p { color: #5b7083; font-size: .9rem; margin: 0 0 .4rem; min-height: 3.6em; }
.wo-step { font-family: 'JetBrains Mono', monospace; font-size: .72rem; color: #0d9488; font-weight: 600; }

/* Pills */
.wo-pill { display: inline-block; padding: .15rem .6rem; border-radius: 999px; font-size: .78rem; font-weight: 600; margin: 0 .3rem .3rem 0; }

/* Native widgets */
[data-testid="stDataFrame"], [data-testid="stPlotlyChart"], [data-testid="stImage"] img {
  border-radius: 14px;
}
[data-testid="stPlotlyChart"], [data-testid="stDataFrame"] {
  background: #fff; border: 1px solid #e3ebf0; overflow: hidden; box-shadow: 0 8px 24px -22px rgba(15, 37, 55, .35);
}
[data-testid="stImage"] img { border: 1px solid #e3ebf0; background: #fff; }
div[data-testid="stVerticalBlockBorderWrapper"] { border-radius: 16px; }
.stButton button, .stDownloadButton button { border-radius: 10px; font-weight: 600; }
[data-testid="stAlert"] { border-radius: 14px; }
</style>
"""

_HELIX_PAIRS = 9


def _helix_svg(width: int = 260, height: int = 140) -> str:
    """A small double helix with A/C/G/T-coloured base pairs, drawn as inline SVG."""
    import math

    cols = list(BASE_COLORS.values())
    n, amp, mid = 60, height * 0.36, height / 2
    xs = [width * i / (n - 1) for i in range(n)]
    s1 = " ".join(f"{x:.1f},{mid + amp * math.sin(x / width * 2.2 * math.pi):.1f}" for x in xs)
    s2 = " ".join(f"{x:.1f},{mid - amp * math.sin(x / width * 2.2 * math.pi):.1f}" for x in xs)
    rungs = []
    for k in range(_HELIX_PAIRS * 2 + 1):
        x = width * (k + 0.5) / (_HELIX_PAIRS * 2 + 1)
        y1 = mid + amp * math.sin(x / width * 2.2 * math.pi)
        y2 = mid - amp * math.sin(x / width * 2.2 * math.pi)
        c = cols[k % 4]
        rungs.append(f'<line x1="{x:.1f}" y1="{y1:.1f}" x2="{x:.1f}" y2="{y2:.1f}" '
                     f'stroke="{c}" stroke-width="4" stroke-linecap="round" opacity=".85"/>')
    return (
        f'<svg class="wo-helix" width="{width}" height="{height}" viewBox="0 0 {width} {height}">'
        + "".join(rungs)
        + f'<polyline points="{s1}" fill="none" stroke="#5eead4" stroke-width="3.2" stroke-linecap="round"/>'
        + f'<polyline points="{s2}" fill="none" stroke="#a5b4fc" stroke-width="3.2" stroke-linecap="round"/>'
        + "</svg>"
    )


def setup_page(title: str, icon: str | None = None) -> None:
    """First call on every page: page config, global CSS, sidebar branding."""
    st.set_page_config(page_title=f"{title} · WinterOmics", page_icon=icon or str(ASSETS / "icon.svg"),
                       layout="wide")
    st.markdown(_CSS, unsafe_allow_html=True)
    st.logo(str(ASSETS / "logo_light.svg"), icon_image=str(ASSETS / "icon.svg"), size="large")
    st.sidebar.markdown(
        '<div class="wo-side-foot">Ion Torrent targeted cancer panel · hg19<br>'
        "Separating homopolymer sequencing noise from real indels.</div>",
        unsafe_allow_html=True,
    )


def hero(title: str, subtitle: str, kicker: str = "Homopolymer QC") -> None:
    st.markdown(
        f'<div class="wo-hero"><span class="wo-kicker">🧬 {html.escape(kicker)}</span>'
        f"<h1>{html.escape(title)}</h1><p>{html.escape(subtitle)}</p>{_helix_svg()}</div>",
        unsafe_allow_html=True,
    )


def kpis(items: list[tuple[str, str, str]], accents: list[str] | None = None) -> None:
    """Row of metric cards. items = [(label, value, hint)]."""
    accents = accents or [TEAL, INDIGO, "#db2777", "#f59e0b", "#0ea5e9", "#16a34a"]
    cards = "".join(
        f'<div class="wo-kpi" style="--accent:{accents[i % len(accents)]}">'
        f'<div class="lbl">{html.escape(lbl)}</div><div class="val">{html.escape(val)}</div>'
        f'<div class="hint">{html.escape(hint)}</div></div>'
        for i, (lbl, val, hint) in enumerate(items)
    )
    st.markdown(f'<div class="wo-kpis">{cards}</div>', unsafe_allow_html=True)


def section(title: str, caption: str | None = None) -> None:
    st.markdown(f'<div class="wo-section"><span class="dot"></span><h3>{html.escape(title)}</h3></div>',
                unsafe_allow_html=True)
    if caption:
        st.markdown(f'<div class="wo-section-cap">{html.escape(caption)}</div>', unsafe_allow_html=True)


def pill(text: str, color: str) -> str:
    return (f'<span class="wo-pill" style="background:{color}1f;color:{color};'
            f'border:1px solid {color}55">{html.escape(text)}</span>')


def style(fig: go.Figure, height: int = 420, title: str | None = None) -> go.Figure:
    fig.update_layout(height=height, title=dict(text=title or "", font=dict(size=15, color=INK), x=0.01,
                                                y=0.98, yanchor="top"),
                      margin=dict(l=16, r=16, t=70 if title else 40, b=16))
    return fig


def fmt_int(n: float) -> str:
    return f"{int(n):,}".replace(",", "\u202f")
