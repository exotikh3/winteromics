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
# Clean "pharma" look: white surfaces, one confident green, slate text.
# TEAL / INDIGO keep their names (pages use them) but are now primary / deep green.
TEAL, INDIGO, NAVY, INK, MUTED = "#00875a", "#005c3c", "#003d29", "#1f2a37", "#6b7480"
GRID = "#e7ecea"

# Conventional nucleotide colours (as in genome browsers / Sanger traces)
BASE_COLORS = {"A": "#16a34a", "C": "#2563eb", "G": "#f59e0b", "T": "#dc2626"}

CLASS_COLORS = {
    "noise": "#a3acb6",
    "germline_het": "#00875a",
    "germline_hom": "#003d29",
    "somatic": "#2563eb",
    "low_confidence": "#d97706",
    "low_depth": "#d5dbe0",
}
CLASS_LABELS = {
    "noise": "Sequencing noise",
    "germline_het": "Germline (het)",
    "germline_hom": "Germline (hom)",
    "somatic": "Somatic",
    "low_confidence": "Low confidence",
    "low_depth": "Low depth",
}
COHORT_COLORS = {"tumor": "#2563eb", "blood": "#b91c1c", "all": "#00875a"}

# Sequential scale for "how noisy": white -> green -> deep green
NOISE_SCALE = ["#ffffff", "#dff3e9", "#9fdcbd", "#3fb382", "#00875a", "#003d29"]

FONT = "Inter, 'Segoe UI', system-ui, sans-serif"

pio.templates["winteromics"] = go.layout.Template(
    layout=dict(
        font=dict(family=FONT, color=INK, size=13),
        colorway=[TEAL, "#2563eb", "#94a3b8", "#d97706", INDIGO, "#7dd3a8", "#b91c1c", "#475569"],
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
h1, h2, h3 { letter-spacing: -0.02em; color: #1f2a37; }
h3 { font-weight: 700; }

/* Sidebar: white, thin green rule */
section[data-testid="stSidebar"] { background: #ffffff; border-right: 1px solid #e7ecea; }
section[data-testid="stSidebar"] * { color: #1f2a37; }
section[data-testid="stSidebar"] a[data-testid="stSidebarNavLink"] { border-radius: 8px; }
section[data-testid="stSidebar"] a[data-testid="stSidebarNavLink"]:hover { background: #f0f7f3; }
section[data-testid="stSidebar"] a[aria-current="page"] {
  background: #e6f4ed !important; box-shadow: inset 3px 0 0 #00875a;
}
section[data-testid="stSidebar"] a[aria-current="page"] span { color: #005c3c; font-weight: 600; }
section[data-testid="stSidebar"] [data-testid="stLogo"] { height: 2.6rem; }
.wo-side-foot { font-size: .78rem; color: #6b7480 !important; line-height: 1.5; margin-top: .5rem; }

/* Hero banner: white card, green accent bar */
.wo-hero {
  position: relative; overflow: hidden; border-radius: 14px; padding: 30px 36px 26px;
  margin-bottom: 1.6rem; color: #1f2a37; background: linear-gradient(100deg, #ffffff 55%, #eef8f2 100%);
  border: 1px solid #e7ecea; border-left: 6px solid #00875a;
  box-shadow: 0 10px 30px -24px rgba(0, 61, 41, .45);
}
.wo-hero .wo-kicker {
  display: inline-flex; gap: .5rem; align-items: center; font-size: .72rem; font-weight: 700;
  letter-spacing: .14em; text-transform: uppercase; color: #00875a;
  background: #e6f4ed; border: 1px solid #bfe3cf; padding: .28rem .7rem; border-radius: 999px;
}
.wo-hero h1 {
  color: #003d29; font-size: 2.05rem; font-weight: 800; margin: .7rem 0 .35rem; line-height: 1.15;
  max-width: min(760px, calc(100% - 300px)); padding: 0;
}
.wo-hero p { color: #4b5563; font-size: 1.02rem; max-width: min(720px, calc(100% - 300px)); margin: 0; }
.wo-hero svg.wo-helix { position: absolute; right: 26px; top: 50%; transform: translateY(-50%); opacity: .95; }
@media (max-width: 1000px) { .wo-hero svg.wo-helix { display: none; } .wo-hero h1, .wo-hero p { max-width: 100%; } }

/* KPI cards */
.wo-kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 14px; margin: .2rem 0 1.4rem; }
.wo-kpi {
  background: #fff; border: 1px solid #e7ecea; border-radius: 12px; padding: 16px 18px 14px;
  box-shadow: 0 1px 2px rgba(15, 37, 55, .04), 0 8px 24px -18px rgba(15, 37, 55, .25);
  position: relative; overflow: hidden;
}
.wo-kpi::before { content: ""; position: absolute; inset: 0 auto 0 0; width: 4px; background: var(--accent, #00875a); }
.wo-kpi .lbl { font-size: .74rem; font-weight: 600; letter-spacing: .08em; text-transform: uppercase; color: #6b7480; }
.wo-kpi .val { font-size: 1.85rem; font-weight: 800; color: #1f2a37; margin-top: .2rem; font-variant-numeric: tabular-nums; }
.wo-kpi .hint { font-size: .8rem; color: #8a939c; margin-top: .1rem; }

/* Section titles */
.wo-section { display: flex; align-items: baseline; gap: .7rem; margin: 1.6rem 0 .5rem; }
.wo-section h3 { margin: 0; padding: 0; font-size: 1.2rem; }
.wo-section .dot { width: 9px; height: 9px; border-radius: 3px; background: #00875a; transform: translateY(-2px); }
.wo-section-cap { color: #6b7480; font-size: .9rem; margin: -.2rem 0 .7rem; }

/* Feature cards on Home */
.wo-card {
  background: #fff; border: 1px solid #e7ecea; border-radius: 12px; padding: 20px 20px 8px; height: 100%;
  box-shadow: 0 8px 24px -20px rgba(15, 37, 55, .35); transition: transform .15s, box-shadow .15s;
}
.wo-card:hover { transform: translateY(-2px); box-shadow: 0 14px 30px -18px rgba(0, 135, 90, .35); }
.wo-card .ic {
  width: 40px; height: 40px; border-radius: 12px; display: grid; place-items: center; font-size: 1.2rem;
  background: #e6f4ed; margin-bottom: .7rem;
}
.wo-card h4 { margin: 0 0 .3rem; font-size: 1.02rem; color: #1f2a37; padding: 0; }
.wo-card p { color: #6b7480; font-size: .9rem; margin: 0 0 .4rem; min-height: 3.6em; }
.wo-step { font-family: 'JetBrains Mono', monospace; font-size: .72rem; color: #00875a; font-weight: 600; }

/* Pills */
.wo-pill { display: inline-block; padding: .15rem .6rem; border-radius: 999px; font-size: .78rem; font-weight: 600; margin: 0 .3rem .3rem 0; }

/* Native widgets */
[data-testid="stDataFrame"], [data-testid="stPlotlyChart"], [data-testid="stImage"] img {
  border-radius: 14px;
}
[data-testid="stPlotlyChart"], [data-testid="stDataFrame"] {
  background: #fff; border: 1px solid #e7ecea; overflow: hidden; box-shadow: 0 8px 24px -22px rgba(15, 37, 55, .35);
}
[data-testid="stImage"] img { border: 1px solid #e7ecea; background: #fff; }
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
        + f'<polyline points="{s1}" fill="none" stroke="#00875a" stroke-width="3.2" stroke-linecap="round"/>'
        + f'<polyline points="{s2}" fill="none" stroke="#7dd3a8" stroke-width="3.2" stroke-linecap="round"/>'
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
    accents = accents or [TEAL, INDIGO, "#2563eb", "#d97706", "#7dd3a8", "#475569"]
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
