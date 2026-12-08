"""
Gene Target Intelligence — Unified Clinical Dashboard

Tabs
  1. Target Profile      — identity card, key metrics, AI narrative
  2. Clinical Evidence   — disease associations, drug landscape, mechanisms
  3. Expression Atlas    — tissue RNA, protein IHC, mass spec, cell-type
  4. Biology             — pathway memberships, causal perturbations
  5. Mechanistic Insight — KG chains, Sankey, drug pipeline, disease evidence, LINCS
  6. How It Works        — agent pipeline diagram

Run from gene_agent/:
    streamlit run app.py --server.port 8501
"""

import os, sys, json, math, re
import numpy as np
import streamlit as st
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

sys.path.insert(0, os.path.dirname(__file__))
import config
from coordinator        import assemble_target_dossier
from llm                import generate_narrative as llm_narrative
from llm                import generate_holistic_narrative
from agents.harmonizer   import suggest as gene_suggest
from agents.perturbation import enrich_lincs_signature, SEX_LINKED_GENES
from graph.loader       import kg_available
from graph.chains       import extract_chains, compute_top_stats
from graph.schema       import NODE_COLORS

# ── Page config ────────────────────────────────────────────────────────────────

st.set_page_config(
    page_title="Gene Target Intelligence",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Password gate ──────────────────────────────────────────────────────────────

import hmac

def _check_password() -> bool:
    if st.session_state.get("_auth"):
        return True
    _demo_pwd = os.environ.get("DEMO_PASSWORD", "")
    if not _demo_pwd:
        st.session_state["_auth"] = True
        return True
    st.markdown("## Gene Target Intelligence")
    pwd = st.text_input("Demo password", type="password", placeholder="Enter password to access")
    if pwd and hmac.compare_digest(pwd.encode(), _demo_pwd.encode()):
        st.session_state["_auth"] = True
        st.rerun()
    elif pwd:
        st.error("Incorrect password.")
    return False

if not _check_password():
    st.stop()

# ── Global CSS ─────────────────────────────────────────────────────────────────

st.markdown("""
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@300;400;500;600;700&display=swap');

/* ── Chrome removal ───────────────────────────────────── */
/* Hide specific chrome elements but NOT stToolbar itself —         */
/* stExpandSidebarButton lives inside stToolbar and must stay       */
/* visible so the user can re-open a collapsed sidebar.             */
#MainMenu { visibility: hidden !important; }
footer { visibility: hidden !important; }
[data-testid="stStatusWidget"] { display: none !important; }
[data-testid="stToolbarActions"] { display: none !important; }
[data-testid="stDeployButton"] { display: none !important; }
.stDecoration { display: none !important; }
.viewerBadge_container__1QSob { display: none !important; }

/* ── Base typography + background ─────────────────────── */
html, body, [class*="css"] {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
}
.stApp {
    background-color: #0F172A;
}
.main .block-container {
    padding-top: 1.25rem;
    padding-left: 2rem;
    padding-right: 2rem;
    max-width: 100%;
}

/* ── Sidebar ──────────────────────────────────────────── */
[data-testid="stSidebar"] {
    background-color: #1E293B !important;
    border-right: 1px solid #334155 !important;
}

/* ── Sidebar buttons ──────────────────────────────────── */
[data-testid="stSidebar"] .stButton > button {
    font-size: 0.78rem !important;
    padding: 0.28rem 0.4rem !important;
    background-color: #263548 !important;
    border: 1px solid #334155 !important;
    color: #CBD5E1 !important;
    border-radius: 6px !important;
    font-weight: 500 !important;
}
[data-testid="stSidebar"] .stButton > button:hover {
    background-color: #1D3461 !important;
    border-color: #3B82F6 !important;
    color: #93C5FD !important;
}

/* ── Card containers (st.container border=True) ───────── */
[data-testid="stVerticalBlockBorderWrapper"] {
    background-color: #1E293B !important;
    border-radius: 12px !important;
    border: 1px solid #334155 !important;
    box-shadow: 0 2px 8px rgba(0,0,0,0.35) !important;
    margin-bottom: 1rem !important;
}

/* ── Tab pill navigation ──────────────────────────────── */
.stTabs [data-baseweb="tab-list"] {
    gap: 2px !important;
    background-color: #172235 !important;
    border-radius: 10px !important;
    padding: 4px !important;
    border-bottom: none !important;
}
.stTabs [data-baseweb="tab"] {
    border-radius: 7px !important;
    font-size: 0.84rem !important;
    font-weight: 500 !important;
    padding: 0.45rem 1.1rem !important;
    color: #64748B !important;
    border: none !important;
    background-color: transparent !important;
    transition: all 0.15s ease !important;
}
.stTabs [data-baseweb="tab"]:hover {
    background-color: rgba(255,255,255,0.06) !important;
    color: #94A3B8 !important;
}
.stTabs [aria-selected="true"] {
    background-color: #1E293B !important;
    color: #F1F5F9 !important;
    font-weight: 600 !important;
    box-shadow: 0 1px 4px rgba(0,0,0,0.45) !important;
}
.stTabs [data-baseweb="tab-highlight"],
.stTabs [data-baseweb="tab-border"] {
    display: none !important;
}

/* ── Section headers ──────────────────────────────────── */
div[data-testid="stMarkdownContainer"] h3 {
    font-size: 1.0rem !important;
    font-weight: 700 !important;
    color: #F1F5F9 !important;
    padding-bottom: 0.5rem !important;
    border-bottom: 2px solid #334155 !important;
    margin-top: 0 !important;
    margin-bottom: 0.5rem !important;
}
div[data-testid="stMarkdownContainer"] h4 {
    font-size: 0.88rem !important;
    font-weight: 600 !important;
    color: #E2E8F0 !important;
    margin-bottom: 0.25rem !important;
    margin-top: 0.75rem !important;
}

/* ── Section captions ─────────────────────────────────── */
.section-cap {
    font-size: 0.82rem;
    color: #64748B;
    margin-bottom: 0.75rem;
    line-height: 1.5;
}

/* ── Gene hero header ─────────────────────────────────── */
.gene-hero {
    display: flex;
    align-items: baseline;
    flex-wrap: wrap;
    gap: 16px;
    padding: 0.75rem 0 1.25rem;
}
.gene-hero-symbol {
    font-size: 2.2rem;
    font-weight: 800;
    color: #F1F5F9;
    letter-spacing: -0.03em;
    line-height: 1;
}
.gene-hero-ids {
    font-size: 0.82rem;
    color: #475569;
}

/* ── Metric cards ─────────────────────────────────────── */
[data-testid="stMetric"] {
    background: #1E293B !important;
    border: 1px solid #334155 !important;
    border-radius: 10px !important;
    padding: 1rem 1.25rem !important;
    box-shadow: 0 2px 6px rgba(0,0,0,0.3) !important;
}
[data-testid="stMetricValue"] {
    font-size: 1.9rem !important;
    font-weight: 700 !important;
    color: #F1F5F9 !important;
}
[data-testid="stMetricLabel"] {
    font-size: 0.72rem !important;
    text-transform: uppercase !important;
    letter-spacing: 0.08em !important;
    color: #64748B !important;
    font-weight: 600 !important;
}

/* ── Data tables ──────────────────────────────────────── */
[data-testid="stDataFrame"] table {
    font-size: 0.84rem !important;
}
[data-testid="stDataFrame"] th {
    font-weight: 600 !important;
    font-size: 0.78rem !important;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: #94A3B8;
}

/* ── Narrative callout ────────────────────────────────── */
.narrative-box {
    background: #1A3352;
    border-left: 4px solid #3B82F6;
    padding: 1rem 1.25rem;
    border-radius: 0 8px 8px 0;
    font-size: 0.93rem;
    line-height: 1.7;
    color: #CBD5E1;
}

/* ── Phase badges ─────────────────────────────────────── */
.badge {
    display: inline-block;
    padding: 2px 9px;
    border-radius: 12px;
    font-size: 0.75rem;
    font-weight: 600;
    letter-spacing: 0.03em;
}

/* ── Sidebar brand ────────────────────────────────────── */
.sidebar-brand {
    padding: 1.25rem 0 1rem;
    border-bottom: 1px solid #334155;
    margin-bottom: 1rem;
}
.sidebar-brand-name {
    font-size: 0.97rem;
    font-weight: 700;
    color: #F1F5F9;
}
.sidebar-brand-tagline {
    font-size: 0.70rem;
    color: #475569;
    margin-top: 2px;
    letter-spacing: 0.04em;
    text-transform: uppercase;
}

/* ── Divider refinement ───────────────────────────────── */
[data-testid="stDivider"] hr,
hr {
    border: none !important;
    border-top: 1px solid #334155 !important;
    margin: 1rem 0 !important;
}
</style>
""", unsafe_allow_html=True)

# ── Helper constants ───────────────────────────────────────────────────────────

PHASE_LABEL = {
    "APPROVED":   "Approved",
    "PHASE_4":    "Phase IV",
    "PHASE_3":    "Phase III",
    "PHASE_2":    "Phase II",
    "PHASE_1":    "Phase I",
    "PRECLINICAL":"Preclinical",
}
PHASE_ORDER = {"APPROVED": 0, "PHASE_4": 1, "PHASE_3": 2,
               "PHASE_2": 3, "PHASE_1": 4, "PRECLINICAL": 5, "": 6}

LEVEL_SCORE = {"High": 3, "Medium": 2, "Low": 1, "Not detected": 0}

# ── Gradient palette (dark low → bright high for dark-mode tables) ─────────────
_PALETTES = {
    "blues":   ("#1E3A5F", "#60A5FA"),
    "reds":    ("#4A1515", "#F87171"),
    "oranges": ("#4A2A10", "#FB923C"),
    "purples": ("#2D1B55", "#C084FC"),
    "greens":  ("#0F3525", "#4ADE80"),
    "amber":   ("#4A2D0A", "#FCD34D"),
}

def _hex_to_rgb(h: str):
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)

def _grad(series: pd.Series, palette: str = "blues") -> list[str]:
    """Return a list of CSS background-color strings (dark-mode palettes)."""
    low, high = _PALETTES.get(palette, _PALETTES["blues"])
    r0, g0, b0 = _hex_to_rgb(low)
    r1, g1, b1 = _hex_to_rgb(high)
    mn, mx = series.min(), series.max()
    rng = mx - mn if mx != mn else 1
    styles = []
    for v in series:
        try:
            t = max(0.0, min(1.0, (float(v) - mn) / rng))
        except (TypeError, ValueError):
            t = 0.0
        r = int(r0 + (r1 - r0) * t)
        g = int(g0 + (g1 - g0) * t)
        b = int(b0 + (b1 - b0) * t)
        # Dark low → bright high: low t = dark bg needs light text
        fg = "#0F172A" if t > 0.6 else "#E2E8F0"
        styles.append(f"background-color: rgb({r},{g},{b}); color: {fg}")
    return styles

def _apply_grad(df: pd.DataFrame, col: str, palette: str = "blues"):
    return df.style.apply(_grad, palette=palette, subset=[col], axis=0)


def _phase_num(p: str) -> int:
    return PHASE_ORDER.get(str(p).upper(), 6)


# ── Shared Plotly dark layout ──────────────────────────────────────────────────
_PLOT_LAYOUT = dict(
    paper_bgcolor="#1E293B",
    plot_bgcolor="#172235",
    font=dict(family="Inter, sans-serif", size=11, color="#CBD5E1"),
    coloraxis_showscale=False,
)

# Phase bar chart axis colours (shared between Tab 1 and Tab 2)
_PHASE_COLORS = {
    "Approved": "#22D3EE", "Phase IV": "#60A5FA", "Phase III": "#818CF8",
    "Phase II": "#F59E0B", "Phase I": "#F97316", "Preclinical": "#475569",
}


def _h_bar(df: pd.DataFrame, x: str, y: str, color: str, title: str,
           height: int = 340, cmap: str = "Blues") -> go.Figure:
    """Horizontal bar chart with dark clinical styling."""
    fig = px.bar(
        df.sort_values(x, ascending=True).tail(25),
        x=x, y=y, orientation="h",
        color=x, color_continuous_scale=cmap,
        height=height,
    )
    fig.update_layout(
        **_PLOT_LAYOUT,
        margin=dict(l=0, r=20, t=32 if title else 8, b=0),
        title=dict(text=title or "", font=dict(size=13, color="#CBD5E1")),
        yaxis=dict(tickfont=dict(size=10, color="#94A3B8"), gridcolor="#263548"),
        xaxis=dict(title="", gridcolor="#263548",
                   tickfont=dict(color="#94A3B8"), showticklabels=True),
    )
    return fig


def _dot_plot(df: pd.DataFrame, x: str, y: str, x_title: str = "",
              title: str = "", height: int = 400) -> go.Figure:
    """
    Horizontal dotplot: one dot per row, position encodes value.
    Single fixed colour — position alone communicates magnitude.
    """
    fig = px.scatter(
        df.sort_values(x, ascending=True),
        x=x, y=y,
        height=height,
    )
    fig.update_traces(marker=dict(size=10, opacity=0.85, color="#60A5FA", line=dict(width=0)))
    fig.update_layout(
        **_PLOT_LAYOUT,
        margin=dict(l=0, r=24, t=36 if title else 12, b=8),
        title=dict(text=title or "", font=dict(size=13, color="#CBD5E1")),
        yaxis=dict(tickfont=dict(size=10, color="#94A3B8"), gridcolor="#263548"),
        xaxis=dict(
            title=x_title or x, gridcolor="#263548",
            tickfont=dict(color="#94A3B8"),
            zeroline=True, zerolinecolor="#334155",
        ),
    )
    return fig


def _enrichr_dotplot(rows: list, title: str) -> "go.Figure | None":
    """
    Enrichment dotplot: X = -log10(padj), Y = pathway term,
    dot size = N overlapping genes, dot colour = -log10(padj).
    Gene names surfaced on hover.
    """
    if not rows:
        return None
    df = pd.DataFrame(rows)
    df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-10))
    df = df.sort_values("neg_log10_padj", ascending=True)
    df["label"] = df["term"].str[:55].where(
        df["term"].str.len() <= 55,
        df["term"].str[:52] + "…",
    )
    df["gene_str"] = df["genes"].apply(
        lambda g: ", ".join(g[:15]) + ("…" if len(g) > 15 else "") if isinstance(g, list) else ""
    )
    max_n = max(df["n_genes"].max(), 1)
    # Map N to marker pixel size: 7–22 px range
    df["msize"] = 7 + (df["n_genes"] / max_n) * 15

    fig = go.Figure(go.Scatter(
        x=df["neg_log10_padj"],
        y=df["label"],
        mode="markers",
        marker=dict(
            size=df["msize"],
            color=df["neg_log10_padj"],
            colorscale="Viridis",
            colorbar=dict(
                title=dict(text="-log10(padj)", font=dict(color="#94A3B8", size=10)),
                tickfont=dict(color="#94A3B8", size=9),
                thickness=11,
                len=0.75,
                x=1.01,
            ),
            line=dict(width=0),
            opacity=0.9,
        ),
        customdata=list(zip(df["padj"], df["n_genes"], df["gene_str"], df["term"])),
        hovertemplate=(
            "<b>%{customdata[3]}</b><br>"
            "padj: %{customdata[0]:.4f}<br>"
            "N genes: %{customdata[1]}<br>"
            "Genes: %{customdata[2]}"
            "<extra></extra>"
        ),
    ))
    fig.update_layout(
        **_PLOT_LAYOUT,
        title=dict(text=title, font=dict(size=12, color="#CBD5E1")),
        margin=dict(l=0, r=70, t=36, b=8),
        height=max(260, len(rows) * 36 + 70),
        xaxis=dict(
            title="-log10(adjusted p-value)",
            gridcolor="#263548",
            tickfont=dict(color="#94A3B8"),
            zeroline=False,
        ),
        yaxis=dict(
            tickfont=dict(size=9, color="#94A3B8"),
            gridcolor="#263548",
        ),
    )
    return fig


def _cap(text: str):
    text = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', text)
    text = re.sub(r'\*(.+?)\*', r'<em>\1</em>', text)
    st.markdown(f'<p class="section-cap">{text}</p>', unsafe_allow_html=True)


def _section_card():
    """Bordered card container. Gracefully falls back to plain container on older Streamlit."""
    try:
        return st.container(border=True)
    except TypeError:
        return st.container()


# ── Cache helpers ──────────────────────────────────────────────────────────────

@st.cache_data(ttl=300, show_spinner=False)
def _cached_suggest(prefix: str) -> list[str]:
    return gene_suggest(prefix, size=6)

# ── Sidebar ────────────────────────────────────────────────────────────────────

with st.sidebar:
    st.markdown("""
    <div class="sidebar-brand">
        <div style="display:flex;align-items:center;gap:10px">
            <span style="font-size:1.4rem;line-height:1">🔬</span>
            <div>
                <div class="sidebar-brand-name">Gene Target Intelligence</div>
                <div class="sidebar-brand-tagline">Clinical Target Profiler</div>
            </div>
        </div>
    </div>
    """, unsafe_allow_html=True)

    # Apply any pending gene selection BEFORE the widget renders.
    # Buttons can't write to a widget key after it's instantiated, so they write
    # to "_gene_pending" instead; we transfer it here on the next run.
    if "_gene_pending" in st.session_state:
        st.session_state["gene_sym"] = st.session_state.pop("_gene_pending")

    if "gene_sym" not in st.session_state:
        st.session_state["gene_sym"] = ""

    typed_raw = st.text_input(
        "Gene symbol or alias",
        placeholder="e.g. EGFR, KRAS, AAT, cMyc",
        label_visibility="collapsed",
        key="gene_sym",
    ).strip()
    gene_input = typed_raw.upper()

    # Guard: sidebar collapse can transiently return empty string — keep last
    # known gene so the main content doesn't blank out mid-session.
    if gene_input:
        st.session_state["_last_gene"] = gene_input
    elif st.session_state.get("_last_gene"):
        gene_input = st.session_state["_last_gene"]

    # ── Live suggestions (fires when ≥ 2 chars typed) ─────────────────────────
    if len(typed_raw) >= 2:
        _suggestions = _cached_suggest(typed_raw)
        _suggestions = [s for s in _suggestions if s.upper() != gene_input][:5]
        if _suggestions:
            st.caption("Did you mean?")
            _sug_cols = st.columns(len(_suggestions))
            for _sc, _sg in zip(_sug_cols, _suggestions):
                if _sc.button(_sg, key=f"sug_{_sg}", use_container_width=True):
                    st.session_state["_gene_pending"] = _sg
                    st.rerun()

    st.caption("Quick examples")
    _cols = st.columns(4)
    for _i, _g in enumerate(["EGFR", "KRAS", "TP53", "BRAF"]):
        if _cols[_i].button(_g, key=f"sb_{_g}"):
            st.session_state["_gene_pending"] = _g
            st.rerun()

    _cols2 = st.columns(4)
    for _i, _g in enumerate(["PDE4B", "AR", "ESR1", "ERBB2"]):
        if _cols2[_i].button(_g, key=f"sb2_{_g}"):
            st.session_state["_gene_pending"] = _g
            st.rerun()

    # ── Status + API key (collapsible at bottom) ───────────────────────────────
    st.divider()
    _kg_ok = kg_available()

    with st.expander("⚙️  Settings & Status", expanded=False):
        if _kg_ok:
            st.success("Knowledge graph ✓", icon="🕸️")
        else:
            st.warning("KG not built\n`python ingestion/build_graph.py`")

        st.markdown("**AI Narrative**")
        _user_groq = st.text_input(
            "Groq API key",
            type="password",
            placeholder="gsk_…" if not config.GROQ_API_KEY else "Using server key",
            label_visibility="collapsed",
            help="console.groq.com — free tier ~14,400 req/day. Used for this browser session only.",
        ).strip()
        # Resolve the key per script run. Widget values are per browser session,
        # whereas `config` is a module shared by every session in this process —
        # writing to config.GROQ_API_KEY would hand one visitor's key to everyone.
        groq_key = _user_groq or config.GROQ_API_KEY

        if groq_key:
            st.success("AI synthesis active", icon="✨")
        else:
            st.caption("Add a Groq API key to enable AI narrative.")

if not gene_input:
    st.markdown("""
    <div style="display:flex;flex-direction:column;align-items:center;justify-content:center;
                min-height:60vh;text-align:center;gap:1.5rem;padding:2rem">
        <div style="font-size:3rem;line-height:1">🔬</div>
        <h1 style="font-size:1.75rem;font-weight:800;color:#F1F5F9;margin:0;letter-spacing:-0.02em">
            Gene Target Intelligence
        </h1>
        <p style="color:#475569;font-size:0.97rem;max-width:480px;line-height:1.65;margin:0">
            Enter a gene symbol in the sidebar to generate a comprehensive
            clinical target dossier — disease associations, drug landscape,
            pathway context, and AI-synthesised mechanistic narrative.
        </p>
    </div>
    """, unsafe_allow_html=True)
    st.stop()

# ── Data assembly ──────────────────────────────────────────────────────────────

@st.cache_data(ttl=3600, show_spinner=False)
def _load_dossier(gene: str) -> dict:
    return assemble_target_dossier(gene)

@st.cache_data(ttl=3600, show_spinner=False)
def _load_kg_stats(gene: str) -> dict:
    return compute_top_stats(gene)

@st.cache_data(ttl=3600, show_spinner=False)
def _load_chains(gene: str, top_k: int = 5) -> list:
    return extract_chains(gene, top_k=top_k)

# Narrative caches are keyed by (gene, api_key) and the key is passed through
# to the Groq call, so:
#   • results are reused when the user re-opens the same tab (no repeat API calls)
#   • a new key immediately invalidates any fallback result cached under the old key
#   • the request is always made with the key the cache entry is labelled with
@st.cache_data(ttl=3600, show_spinner=False)
def _cached_dossier_narrative(gene: str, groq_key: str, dossier: dict) -> str:
    return llm_narrative(dossier, api_key=groq_key)

@st.cache_data(ttl=3600, show_spinner=False)
def _cached_lincs_enrichment(up: tuple, down: tuple) -> dict:
    return enrich_lincs_signature(list(up), list(down))

@st.cache_data(ttl=3600, show_spinner=False)
def _cached_holistic_narrative(
    gene: str, groq_key: str, dossier: dict, chains: list, kg_stats: dict, perturbation: list
) -> str:
    return generate_holistic_narrative(gene, dossier, chains, kg_stats, perturbation,
                                       api_key=groq_key)

with st.spinner(f"Loading dossier for **{gene_input}** …"):
    dossier = _load_dossier(gene_input)

gene        = dossier.get("gene", gene_input)
ensembl_id  = dossier.get("ensembl_id", "")
entrez_id   = dossier.get("entrez_id", "")
diseases    = dossier.get("diseases", [])
drugs       = dossier.get("drugs", [])
drug_mech   = [m for m in dossier.get("drug_mech", []) if m.get("drug")]
pathways    = dossier.get("pathway", [])
perturbation = dossier.get("perturbation", [])
expr        = dossier.get("expression", {})
_resolved_alias = dossier.get("resolved_from", "")

# ── Gene hero header ───────────────────────────────────────────────────────────

_id_parts = []
if ensembl_id: _id_parts.append(f"Ensembl <strong>{ensembl_id}</strong>")
if entrez_id:  _id_parts.append(f"Entrez <strong>{entrez_id}</strong>")
_id_html = (
    f'<span class="gene-hero-ids">{" &nbsp;·&nbsp; ".join(_id_parts)}</span>'
    if _id_parts else ""
)
st.markdown(
    f'<div class="gene-hero">'
    f'<span class="gene-hero-symbol">{gene}</span>'
    f'{_id_html}'
    f'</div>',
    unsafe_allow_html=True,
)

if _resolved_alias:
    st.info(
        f"**{gene_input}** was resolved to the canonical symbol **{gene}** "
        f"(via alias: {_resolved_alias}). All data shown is for {gene}.",
        icon="ℹ️",
    )
elif not ensembl_id:
    st.error(
        f"**{gene_input}** could not be resolved to a known human gene symbol.  \n"
        "Check the spelling or try the canonical HGNC symbol "
        f"(e.g. `POU5F1` instead of `OCT4A`, `TNFRSF1A` instead of `TNFR1`)."
    )

_m1, _m2, _m3, _m4 = st.columns(4)
_m1.metric("Disease associations", len(diseases))
_m2.metric("Drugs & candidates",   len(drugs))
_m3.metric("Pathway memberships",  len(pathways))
_m4.metric("Expression tissues",   len(expr.get("tissue", [])))

st.markdown('<div style="height:0.75rem"></div>', unsafe_allow_html=True)

# ── Tabs ───────────────────────────────────────────────────────────────────────

tab1, tab2, tab3, tab4, tab5, tab6 = st.tabs([
    "🎯  Target Profile",
    "🏥  Clinical Evidence",
    "🔬  Expression Atlas",
    "🧬  Biology",
    "⚙️  Mechanistic Insight",
    "ℹ️  How It Works",
])

# ══════════════════════════════════════════════════════════════════════════════
# Tab 1 — Target Profile
# ══════════════════════════════════════════════════════════════════════════════

with tab1:
    with _section_card():
        st.markdown("### AI Target Narrative")
        _cap("Synthesised from disease associations, drug landscape, pathway context, and expression profile.")

        if not groq_key:
            st.info("Enter a Groq API key in the sidebar to enable the AI narrative.")
        else:
            with st.spinner("Generating narrative …"):
                narrative = _cached_dossier_narrative(gene, groq_key, dossier)
            st.markdown(f'<div class="narrative-box">{narrative}</div>', unsafe_allow_html=True)

    # ── Visual summary row ────────────────────────────────────────────────────
    _vs1, _vs2 = st.columns(2)
    with _vs1:
        with _section_card():
            st.markdown("#### Disease associations")
            _cap("Evidence scores from Open Targets (0 = weak, 1 = strong).")
            if diseases:
                _df_dis_t1 = pd.DataFrame(diseases[:15]).rename(
                    columns={"name": "Disease", "score": "Evidence Score"})
                st.plotly_chart(
                    _h_bar(_df_dis_t1, "Evidence Score", "Disease",
                           "Evidence Score", "", height=380, cmap="Blues"),
                    use_container_width=True, key="t1_dis_bar",
                )
    with _vs2:
        with _section_card():
            st.markdown("#### Drug pipeline")
            _cap("Count of candidates by clinical development stage.")
            if drugs:
                _pc: dict = {}
                for _d in drugs:
                    _ph = PHASE_LABEL.get(str(_d.get("phase", "")), _d.get("phase") or "Unknown")
                    _pc[_ph] = _pc.get(_ph, 0) + 1
                _op = ["Approved", "Phase IV", "Phase III", "Phase II", "Phase I", "Preclinical"]
                _ph_items_t1 = [(p, _pc[p]) for p in _op if p in _pc]
                _ph_items_t1 += [(p, c) for p, c in _pc.items() if p not in _op]
                _df_ph_t1 = pd.DataFrame([{"Phase": p, "Count": c} for p, c in _ph_items_t1])
                _fig_ph_t1 = px.bar(
                    _df_ph_t1, x="Count", y="Phase", orientation="h",
                    color="Phase", color_discrete_map=_PHASE_COLORS,
                    height=max(200, len(_ph_items_t1) * 44),
                )
                _fig_ph_t1.update_layout(
                    **_PLOT_LAYOUT,
                    showlegend=False, margin=dict(l=0, r=20, t=8, b=0),
                    yaxis=dict(tickfont=dict(size=10, color="#94A3B8"), categoryorder="array",
                               categoryarray=list(reversed(_op))),
                    xaxis=dict(title="Number of drugs", gridcolor="#263548",
                               tickfont=dict(size=10, color="#94A3B8")),
                )
                st.plotly_chart(_fig_ph_t1, use_container_width=True, key="t1_phase_bar")

    with _section_card():
        st.markdown("### At a Glance")
        _c1, _c2 = st.columns(2)

        with _c1:
            st.markdown("#### Top disease associations")
            if diseases:
                _df = pd.DataFrame(diseases[:50]).rename(
                    columns={"name": "Disease", "score": "Evidence Score", "id": "EFO/MONDO ID"})
                _keep = [c for c in ["Disease", "Evidence Score"] if c in _df.columns]
                st.dataframe(
                    _apply_grad(_df[_keep], "Evidence Score", "blues"),
                    use_container_width=True, hide_index=True,
                    column_config={"Evidence Score": st.column_config.ProgressColumn(
                        "Evidence Score", min_value=0, max_value=1, format="%.3f")}
                )

        with _c2:
            st.markdown("#### Most advanced therapeutics")
            if drugs:
                _df_dr = pd.DataFrame(drugs[:50])
                _df_dr["Phase"] = _df_dr["phase"].map(lambda p: PHASE_LABEL.get(str(p), p or "—"))
                _df_dr["_order"] = _df_dr["phase"].map(_phase_num)
                _df_dr = _df_dr.sort_values("_order").drop(columns=["_order", "phase"], errors="ignore")
                _keep = [c for c in ["name", "Phase", "moa", "disease"] if c in _df_dr.columns]
                _df_dr = _df_dr[_keep].rename(columns={"name": "Drug", "moa": "Mechanism", "disease": "Indication"})
                st.dataframe(_df_dr, use_container_width=True, hide_index=True)


# ══════════════════════════════════════════════════════════════════════════════
# Tab 2 — Clinical Evidence
# ══════════════════════════════════════════════════════════════════════════════

with tab2:

    with _section_card():
        st.markdown("### Disease Associations")
        _cap("Evidence scores (0–1) represent multi-source association strength from Open Targets. "
             "Scores ≥ 0.5 indicate well-supported genetic, somatic, or expression-based evidence.")

        if diseases:
            _df_dis = pd.DataFrame(diseases).rename(
                columns={"name": "Disease", "score": "Evidence Score", "id": "EFO/MONDO"})
            _cols_dis = [c for c in ["Disease", "Evidence Score", "EFO/MONDO"] if c in _df_dis.columns]
            st.dataframe(
                _apply_grad(_df_dis[_cols_dis], "Evidence Score", "blues")
                    .format({"Evidence Score": "{:.3f}"}),
                use_container_width=True, hide_index=True,
                column_config={"Evidence Score": st.column_config.ProgressColumn(
                    "Evidence Score", min_value=0, max_value=1, format="%.3f")}
            )
        else:
            st.info("No disease associations found in Open Targets.")

    with _section_card():
        st.markdown("### Drug Landscape")
        _cap("All drug candidates and approved medicines targeting this gene, ranked by clinical stage. "
             "Mechanism of action reflects the primary pharmacological interaction.")

        if drugs:
            _pc2: dict = {}
            for _d in drugs:
                _ph2 = PHASE_LABEL.get(str(_d.get("phase", "")), _d.get("phase") or "Unknown")
                _pc2[_ph2] = _pc2.get(_ph2, 0) + 1
            _op2 = ["Approved", "Phase IV", "Phase III", "Phase II", "Phase I", "Preclinical"]
            _ph2_items = [(p, _pc2[p]) for p in _op2 if p in _pc2]
            _ph2_items += [(p, c) for p, c in _pc2.items() if p not in _op2]
            _fig_ph2 = px.bar(
                pd.DataFrame([{"Phase": p, "Count": c} for p, c in _ph2_items]),
                x="Count", y="Phase", orientation="h", color="Phase",
                color_discrete_map=_PHASE_COLORS,
                height=max(160, len(_ph2_items) * 38),
            )
            _fig_ph2.update_layout(
                **_PLOT_LAYOUT,
                showlegend=False, margin=dict(l=0, r=20, t=8, b=8),
                yaxis=dict(tickfont=dict(size=10, color="#94A3B8"), categoryorder="array",
                           categoryarray=list(reversed(_op2))),
                xaxis=dict(title="Number of drugs", gridcolor="#263548",
                           tickfont=dict(size=10, color="#94A3B8")),
            )
            st.plotly_chart(_fig_ph2, use_container_width=True, key="t2_phase_bar")
            st.markdown("")

            _df_dr = pd.DataFrame(drugs)
            _df_dr["Clinical Stage"] = _df_dr["phase"].map(lambda p: PHASE_LABEL.get(str(p), p or "—"))
            _df_dr["_order"] = _df_dr["phase"].map(_phase_num)
            _df_dr = _df_dr.sort_values("_order").drop(columns=["_order", "phase"], errors="ignore")
            _df_dr = _df_dr.rename(columns={"name": "Drug", "moa": "Mechanism of Action", "disease": "Indication"})
            _cols_dr = [c for c in ["Drug", "Clinical Stage", "Mechanism of Action", "Indication"] if c in _df_dr.columns]
            st.dataframe(_df_dr[_cols_dr], use_container_width=True, hide_index=True)
        else:
            st.info("No drug interactions found.")

    with _section_card():
        st.markdown("### Molecular Mechanisms (ChEMBL)")
        _cap("Curated binding mechanisms from ChEMBL. Action types include INHIBITOR, AGONIST, MODULATOR, etc.")

        if drug_mech:
            _df_mech = pd.DataFrame(drug_mech)
            # Mechanism: prefer moa (ChEMBL), fall back to interaction_type (DGIdb),
            # treating literal "NULL" and "null" strings as missing.
            def _pick_mech(row):
                for col in ("moa", "interaction_type"):
                    val = str(row.get(col, "") or "").strip()
                    if val and val.upper() != "NULL":
                        return val
                return "—"
            _df_mech["Mechanism"] = _df_mech.apply(_pick_mech, axis=1)
            _df_mech = _df_mech.rename(columns={
                "drug": "Drug", "action_type": "Action Type",
                "chembl_drug_id": "ChEMBL ID", "source": "Source"})
            # Keep rows that have a drug name; deduplicate on Drug
            _keep_m = [c for c in ["Drug", "Mechanism", "Action Type", "ChEMBL ID", "Source"]
                       if c in _df_mech.columns]
            _valid_drug = _df_mech["Drug"].astype(str).str.strip()
            _df_mech_show = (_df_mech[_valid_drug.str.len() > 0 & ~_valid_drug.str.upper().isin(["NULL", "NONE", ""])]
                             [_keep_m]
                             .drop_duplicates(subset=["Drug"])
                             .reset_index(drop=True))
            if not _df_mech_show.empty:
                st.dataframe(_df_mech_show, use_container_width=True, hide_index=True)
            else:
                st.info("No named drug mechanisms available for this gene.")
        else:
            st.info("No ChEMBL mechanism data available.")


# ══════════════════════════════════════════════════════════════════════════════
# Tab 3 — Expression Atlas
# ══════════════════════════════════════════════════════════════════════════════

_IHC_COLORS = {"High": "#F87171", "Medium": "#FBBF24", "Low": "#60A5FA"}

with tab3:

    with _section_card():
        st.markdown(f"### Bulk RNA Expression — GTEx {config.GTEX_RELEASE}")
        _cap(f"Median TPM across up to {config.GTEX_N_TISSUES} GTEx tissues and sub-compartments. "
             "Dot position and colour both encode expression level.")

        _gtex = expr.get("tissue", [])
        if _gtex:
            _df_gtex = (pd.DataFrame(_gtex)
                        .rename(columns={"tissue": "Tissue", "rna_tpm": "Median TPM"}))
            _df_gtex["Tissue"] = _df_gtex["Tissue"].str.replace("_", " ")
            st.plotly_chart(
                _dot_plot(_df_gtex, "Median TPM", "Tissue", f"Median TPM (GTEx {config.GTEX_RELEASE})",
                          height=max(400, len(_df_gtex) * 17 + 60)),
                use_container_width=True,
            )
        else:
            st.info("GTEx parquet not loaded.")

    with _section_card():
        st.markdown("### Protein Expression — Immunohistochemistry (HPA)")
        _cap("Protein abundance by tissue and cell type (IHC staining, Human Protein Atlas). "
             "Colour encodes level: "
             "<span style='color:#F87171'>High</span> · "
             "<span style='color:#FBBF24'>Medium</span> · "
             "<span style='color:#60A5FA'>Low</span>",
             )

        _hpa = expr.get("protein", [])
        if _hpa:
            _df_hpa = pd.DataFrame(_hpa).rename(
                columns={"tissue": "Tissue", "cell_type": "Cell Type",
                         "protein_level": "Level", "reliability": "Reliability"})
            _df_hpa["Score"] = _df_hpa["Level"].map(lambda v: LEVEL_SCORE.get(v, 0))
            _df_hpa = _df_hpa[_df_hpa["Score"] > 0].copy()
            _df_hpa["Label"] = _df_hpa["Tissue"] + " · " + _df_hpa["Cell Type"]
            _fig_hpa = px.scatter(
                _df_hpa.sort_values("Score", ascending=True),
                x="Score", y="Label",
                color="Level",
                color_discrete_map=_IHC_COLORS,
                hover_data={"Reliability": True, "Score": False},
                height=max(340, len(_df_hpa) * 17 + 60),
            )
            _fig_hpa.update_traces(marker=dict(size=10, line=dict(width=0)))
            _fig_hpa.update_layout(
                **_PLOT_LAYOUT,
                margin=dict(l=0, r=24, t=12, b=8),
                xaxis=dict(tickvals=[1, 2, 3], ticktext=["Low", "Medium", "High"],
                           title="Protein expression level",
                           gridcolor="#263548", tickfont=dict(color="#94A3B8")),
                yaxis=dict(tickfont=dict(size=9, color="#94A3B8")),
                legend=dict(title_text="", orientation="h", y=1.02,
                            font=dict(color="#CBD5E1", size=11)),
            )
            st.plotly_chart(_fig_hpa, use_container_width=True)
        else:
            st.info("HPA IHC parquet not loaded.")

    with _section_card():
        st.markdown("### Protein Abundance — Mass Spectrometry (HPA)")
        _cap("Quantitative protein abundance across tissues by LC-MS/MS (Human Protein Atlas). "
             "Dot position and colour encode mean spectral intensity.")

        _ms = expr.get("protein_ms", [])
        if _ms:
            _df_ms = (pd.DataFrame(_ms)
                      .rename(columns={"tissue": "Tissue", "ms_intensity": "MS Intensity"}))
            st.plotly_chart(
                _dot_plot(_df_ms, "MS Intensity", "Tissue", "MS Intensity (LC-MS/MS)",
                          height=max(340, len(_df_ms) * 17 + 60)),
                use_container_width=True,
            )
        else:
            st.info("HPA MS parquet not loaded.")

    with _section_card():
        st.markdown("### Single-Cell Expression — GTEx snRNA-seq")
        _cap("Mean normalised expression per broad cell type and tissue "
             "(GTEx snRNA-seq atlas, v9 · 8 tissues · 209k cells).")

        _ct = expr.get("cell_type", [])
        if _ct:
            _df_ct = (pd.DataFrame(_ct)
                      .rename(columns={"cell_type": "Cell Type", "tissue": "Tissue",
                                       "mean_expr": "Mean Expression"}))
            _df_ct["Cell Type · Tissue"] = _df_ct["Cell Type"] + " · " + _df_ct["Tissue"]
            st.plotly_chart(
                _dot_plot(_df_ct, "Mean Expression", "Cell Type · Tissue",
                          "Mean normalised expression",
                          height=max(340, len(_df_ct) * 17 + 60)),
                use_container_width=True,
            )
        else:
            st.info("snRNA-seq parquets not loaded.")


# ══════════════════════════════════════════════════════════════════════════════
# Tab 4 — Biology
# ══════════════════════════════════════════════════════════════════════════════

with tab4:

    with _section_card():
        st.markdown("### Pathway Memberships — Reactome")
        _cap("Curated pathway associations from Reactome. All memberships represent experimentally validated "
             "biochemical participation. Broader hierarchical pathways are included at all levels.")

        if pathways:
            _df_pw = pd.DataFrame(pathways).rename(
                columns={"reactome_id": "Reactome ID", "pathway_name": "Pathway"})
            st.dataframe(_df_pw[["Pathway", "Reactome ID"]], use_container_width=True, hide_index=True)
        else:
            st.info("No Reactome pathway data.")

    with _section_card():
        st.markdown("### Causal Perturbations")
        _cap("Tier 1: Reactome pathway memberships.  "
             "Tier 2: OmniPath causal signalling interactions (stimulatory / inhibitory, literature-curated).  "
             "Tier 3: LINCS transcriptomic drug perturbations (requires API key).")

        if perturbation:
            # Separate tier 3 before building the dataframe — its top_up/top_down
            # fields are lists and can't sit alongside scalar rows cleanly.
            _t3_rows  = [r for r in perturbation if r.get("tier") == 3]
            _pert_flat = [r for r in perturbation if r.get("tier") in (1, 2)]

            _df_pert = pd.DataFrame(_pert_flat) if _pert_flat else pd.DataFrame()

            _t2 = _df_pert[_df_pert["tier"] == 2] if not _df_pert.empty and "tier" in _df_pert.columns else pd.DataFrame()
            _t1 = _df_pert[_df_pert["tier"] == 1] if not _df_pert.empty and "tier" in _df_pert.columns else _df_pert

            if not _t1.empty:
                st.markdown("#### Tier 1 — Reactome Pathway Context")
                _t1_show = _t1.rename(columns={
                    "pathway": "Pathway", "effect": "Effect", "reactome_id": "Reactome ID"})
                _keep_t1 = [c for c in ["Pathway", "Effect", "Reactome ID"] if c in _t1_show.columns]
                st.dataframe(_t1_show[_keep_t1].head(50), use_container_width=True, hide_index=True)

            if not _t2.empty:
                st.markdown("#### Tier 2 — OmniPath Causal Interactions")
                _cap("Direct causal edges from the queried gene to its downstream targets, "
                     "literature-curated from OmniPath.")
                _t2_show = _t2.copy()
                if "source" in _t2_show.columns and "target" in _t2_show.columns:
                    _t2_show = _t2_show.rename(columns={
                        "source": "From", "target": "To", "effect": "Effect"
                    })[["From", "To", "Effect"]]
                else:
                    _t2_show = _t2_show.rename(columns={"effect": "Effect"})
                st.dataframe(_t2_show.head(50), use_container_width=True, hide_index=True)

            if _t3_rows:
                t3 = _t3_rows[0]
                st.markdown("#### Tier 3 — L1000 Consensus Signature (SigCom LINCS)")
                _up_genes4  = t3.get("top_up",         [])
                _dn_genes4  = t3.get("top_down",       [])
                _up_scores4 = t3.get("top_up_scores",  [])
                _dn_scores4 = t3.get("top_down_scores",[])
                _has_z = bool(_up_scores4 and _dn_scores4)
                _pert_type = t3.get("pert_type", "Genetic KO")

                if _has_z:
                    _x_title4 = "Perturbation Z-score"
                    _cap(
                        f"{_pert_type} consensus signature from LINCS L1000.  "
                        "X-axis is a Z-score: average standardised transcriptional shift "
                        "across replicate knockdown experiments — not fold change, no per-gene p-value.  "
                        "Positive = upregulated on KO (normally repressed by this gene); "
                        "negative = downregulated on KO (co-regulated or downstream)."
                    )
                else:
                    _x_title4 = "Signature rank  ← more perturbed"
                    _cap(
                        f"{_pert_type} consensus signature from LINCS L1000 (precomputed parquet).  "
                        "X-axis is the rank position in the signature — not fold change or p-value.  "
                        "Genes with the largest absolute shift on knockdown appear furthest from centre.  "
                        "Run the live API path to obtain actual Z-scores."
                    )

                if _up_genes4 or _dn_genes4:
                    _N4 = max(len(_up_genes4), len(_dn_genes4), 1)
                    _lincs_records: list[dict] = []
                    for _i, _g in enumerate(_up_genes4):
                        _s = _up_scores4[_i] if _has_z else float(_N4 - _i)
                        _lincs_records.append({"Gene": _g, "Score": _s, "Direction": "Up on KO"})
                    for _i, _g in enumerate(_dn_genes4):
                        _s = _dn_scores4[_i] if _has_z else -float(_N4 - _i)
                        _lincs_records.append({"Gene": _g, "Score": _s, "Direction": "Down on KO"})

                    # Mark sex-chromosome genes: they reflect the cell-line sex
                    # mix in the consensus signature, not this gene's biology.
                    _sex_hits = sorted({r["Gene"] for r in _lincs_records} & SEX_LINKED_GENES)
                    for _r in _lincs_records:
                        if _r["Gene"] in SEX_LINKED_GENES:
                            _r["Gene"] += " †"
                    if _sex_hits:
                        _cap(f"† Sex-chromosome gene ({', '.join(_sex_hits)}): most likely reflects "
                             "the sex mix of the pooled cell lines, not this gene's biology. "
                             "Excluded from the Enrichr pathway enrichment below.")

                    _df_lincs4 = pd.DataFrame(_lincs_records).sort_values("Score")
                    _fig_lincs4 = px.bar(
                        _df_lincs4, x="Score", y="Gene", orientation="h",
                        color="Direction",
                        color_discrete_map={"Up on KO": "#60A5FA", "Down on KO": "#F87171"},
                        height=max(400, len(_lincs_records) * 22 + 80),
                    )
                    _fig_lincs4.add_vline(x=0, line_color="#475569", line_width=1.5)
                    _fig_lincs4.update_layout(
                        **_PLOT_LAYOUT,
                        showlegend=True,
                        legend=dict(orientation="h", y=1.02, x=0,
                                    font=dict(color="#CBD5E1", size=11), title_text=""),
                        xaxis=dict(title=_x_title4, gridcolor="#263548",
                                   tickfont=dict(color="#94A3B8")),
                        yaxis=dict(tickfont=dict(size=9, color="#CBD5E1"),
                                   gridcolor="#263548"),
                        margin=dict(l=0, r=20, t=8, b=0),
                    )
                    st.plotly_chart(_fig_lincs4, use_container_width=True, key="t4_lincs_diverging")
                else:
                    st.info("No LINCS signature genes available.")
        else:
            st.info("No perturbation data.")


# ══════════════════════════════════════════════════════════════════════════════
# Tab 5 — Mechanistic Insight  (KG chains)
# ══════════════════════════════════════════════════════════════════════════════

def _sankey_fig(gene_id: str, chains: list[dict]) -> go.Figure:
    """Gene → Pathway → Disease → Drug Sankey; link width = chain count through that connection."""
    seen_p, seen_d, seen_dr = {}, {}, {}
    for c in chains:
        if c["pathway"] not in seen_p:  seen_p[c["pathway"]] = len(seen_p)
        if c["disease"] not in seen_d:  seen_d[c["disease"]] = len(seen_d)
        if c["drug"]    not in seen_dr: seen_dr[c["drug"]]   = len(seen_dr)

    pathways = list(seen_p)
    diseases = list(seen_d)
    drugs    = list(seen_dr)
    all_labels = [gene_id] + pathways + diseases + drugs
    node_idx   = {n: i for i, n in enumerate(all_labels)}
    n_types    = (["gene"] + ["pathway"] * len(pathways) +
                  ["disease"] * len(diseases) + ["drug"] * len(drugs))
    node_colors = [NODE_COLORS.get(t, "#888") for t in n_types]

    gp, pd_, dd_ = {}, {}, {}
    for c in chains:
        gp[(gene_id,      c["pathway"])] = gp.get((gene_id, c["pathway"]), 0) + 1
        pd_[(c["pathway"], c["disease"])] = pd_.get((c["pathway"], c["disease"]), 0) + 1
        dd_[(c["disease"], c["drug"])]    = dd_.get((c["disease"], c["drug"]), 0) + 1

    src, tgt, val, lbl = [], [], [], []
    for pair_dict in (gp, pd_, dd_):
        for (s, t), w in pair_dict.items():
            src.append(node_idx[s]); tgt.append(node_idx[t])
            val.append(w);           lbl.append(f"{s} → {t}")

    fig = go.Figure(go.Sankey(
        arrangement="snap",
        node=dict(
            pad=20, thickness=22,
            label=[n[:42] for n in all_labels],
            color=node_colors,
            line=dict(color="rgba(255,255,255,0.15)", width=0.5),
        ),
        link=dict(
            source=src, target=tgt, value=val, label=lbl,
            color="rgba(148,163,184,0.18)",
        ),
    ))
    fig.update_layout(
        height=480,
        margin=dict(l=5, r=5, t=5, b=5),
        paper_bgcolor="#1E293B",
        font=dict(size=11, color="#CBD5E1", family="Inter, sans-serif"),
    )
    return fig


_PHASE_SORT = {v: i for i, v in enumerate(PHASE_LABEL.values())}


def _target_therapy_table(chains: list[dict]) -> None:
    """Per-pathway expanders: each shows a deduplicated disease → drug → phase table."""
    df = pd.DataFrame(chains).rename(columns={
        "pathway": "Pathway", "disease": "Disease",
        "drug": "Drug", "drug_moa": "Mechanism", "phase": "Phase",
    })
    df["Phase"] = df["Phase"].map(lambda p: PHASE_LABEL.get(str(p), p or "—"))
    # Each drug is shown once per disease under its best pathway (graph/chains.py);
    # the tied or weaker pathways that also reach the disease go in "Also via".
    df["Also via"] = df["other_pathways"].map("; ".join)

    # Preserve pathway order from chain ranking (first seen = highest scoring)
    pathway_order = list(dict.fromkeys(df["Pathway"].tolist()))
    for pw in pathway_order:
        grp = (df[df["Pathway"] == pw][["Disease", "Drug", "Mechanism", "Phase", "Also via"]]
               .drop_duplicates()
               .assign(_ord=lambda d: d["Phase"].map(lambda p: _PHASE_SORT.get(p, 99)))
               .sort_values("_ord").drop(columns=["_ord"]))
        n = len(grp)
        label = f"**{pw}** — {n} disease-drug connection{'s' if n != 1 else ''}"
        with st.expander(label, expanded=(n <= 5)):
            st.dataframe(grp, use_container_width=True, hide_index=True)


with tab5:
    if not _kg_ok:
        st.info("Knowledge graph not built — run `python ingestion/build_graph.py` to enable this tab.")
    else:
        with st.spinner("Loading mechanistic data …"):
            kg_stats = _load_kg_stats(gene)
            # Base chains at K=5 — used for LLM narrative (stable cache key)
            _base_chains = _load_chains(gene, 5)

        # ── On-demand KG extension for non-seed genes ─────────────────────────
        if not _base_chains:
            with st.spinner(
                f"**{gene}** not in KG seed list — fetching Open Targets data on demand …"
            ):
                try:
                    from graph.extend_kg import ensure_gene_in_kg
                    added = ensure_gene_in_kg(gene)
                    if added:
                        _load_chains.clear()
                        _load_kg_stats.clear()
                        kg_stats = _load_kg_stats(gene)
                        _base_chains = _load_chains(gene, 5)
                except Exception as _ext_err:
                    st.warning(f"On-demand KG fetch failed: {_ext_err}")

        if not _base_chains:
            st.warning(
                f"No mechanistic data found for **{gene}** in Open Targets.  \n"
                "The gene may lack sufficient disease/drug evidence in the Open Targets database."
            )
        else:
            # ── Integrated Holistic Analysis ───────────────────────────────────
            with _section_card():
                st.markdown("### Integrated Target Analysis")
                _cap(
                    "Holistic synthesis connecting gene biology, pathway context, disease associations, "
                    "drug landscape, and perturbation phenotypes into a unified mechanistic narrative."
                )
                if not groq_key:
                    st.info("Enter a Groq API key in the sidebar to enable the integrated AI analysis.")
                else:
                    with st.spinner("Generating integrated analysis …"):
                        holistic_text = _cached_holistic_narrative(
                            gene, groq_key,
                            dossier, _base_chains, kg_stats, perturbation
                        )
                    st.markdown(f'<div class="narrative-box">{holistic_text}</div>', unsafe_allow_html=True)

            # ── Biological Flow (Sankey) ──────────────────────────────────────
            with _section_card():
                st.markdown("### Biological Flow")
                _cap(
                    "Evidence flow from gene through implicated pathways and diseases to targeted therapies.  "
                    "Link width reflects the number of mechanistic chains through each node pair.  "
                    "Hover any node or link for details."
                )
                _leg = st.columns(4)
                for _lcol, (_lname, _ltype) in zip(_leg, [
                    ("Gene", "gene"), ("Pathway", "pathway"),
                    ("Disease", "disease"), ("Drug", "drug"),
                ]):
                    _lcol.markdown(
                        f'<div style="display:flex;align-items:center;gap:8px;">'
                        f'<div style="width:12px;height:12px;border-radius:3px;'
                        f'background:{NODE_COLORS[_ltype]}"></div>'
                        f'<span style="font-size:0.80rem;color:#94A3B8">{_lname}</span></div>',
                        unsafe_allow_html=True,
                    )
                st.plotly_chart(
                    _sankey_fig(gene, _base_chains), use_container_width=True, key="sankey"
                )

            # ── Pathway-to-Therapy Map ────────────────────────────────────────
            with _section_card():
                st.markdown("### Pathway-to-Therapy Map")
                _cap(
                    "For each biological pathway this gene participates in: "
                    "which diseases are implicated and which drugs address them.  "
                    "Derived from mechanistic chain analysis — chains are scored by "
                    "log-sum of pathway × disease × phase-normalised drug evidence."
                )
                _target_therapy_table(_base_chains)

            # ── Therapeutic chain network ─────────────────────────────────────
            with st.expander("Therapeutic mechanism network", expanded=True):
                _t5_sl, _t5_info = st.columns([3, 2])
                with _t5_sl:
                    _top_k = st.slider(
                        "Network depth — top K per layer",
                        min_value=3, max_value=12, value=5, step=1,
                        help=(
                            "How many pathways, diseases, and drugs per layer. "
                            "K=5 → ≤16 nodes; K=12 → ≤37 nodes. Each K is cached."
                        ),
                    )
                with _t5_info:
                    _est_nodes = 1 + _top_k * 3
                    st.markdown(
                        f'<div style="padding:0.55rem 0;color:#64748B;font-size:0.82rem">'
                        f'Est. nodes: <strong style="color:#CBD5E1">≤ {_est_nodes}</strong>'
                        f'</div>',
                        unsafe_allow_html=True,
                    )
                if _top_k != 5:
                    with st.spinner(f"Loading chains at K={_top_k} …"):
                        _display_chains = _load_chains(gene, _top_k)
                else:
                    _display_chains = _base_chains

                _cap(
                    "Gene → Pathway → Disease → Drug network derived from mechanistic chains.  "
                    "**Amber nodes** (★) are drugs used across multiple diseases — "
                    "potential multi-indication or repurposing candidates.  "
                    "Node size reflects layer depth; hover for details."
                )
                from components.network_viz import render_chain_network
                render_chain_network(gene, _display_chains, height=560, top_k=_top_k)

            # ── Pathway enrichment of LINCS signature (Enrichr) ──────────────
            _t3_enrichr = [r for r in perturbation if r.get("tier") == 3]
            _up_e   = _t3_enrichr[0].get("top_up",   []) if _t3_enrichr else []
            _down_e = _t3_enrichr[0].get("top_down", []) if _t3_enrichr else []

            with st.expander("Pathway enrichment of LINCS knockdown signature (Enrichr)", expanded=True):
                _cap(
                    "Top pathways enriched in the up- and down-regulated gene lists from the "
                    "LINCS L1000 knockdown signature — connects the functional phenotype to "
                    "named pathway biology. Source: Enrichr (Reactome, Hallmarks, KEGG). "
                    "Sex-chromosome genes (e.g. XIST, RPS4Y1) are excluded from the input."
                )
                if not _up_e and not _down_e:
                    st.info(
                        "No LINCS signature available for this gene. "
                        "Enrichment runs automatically when a knockdown signature is found."
                    )
                else:
                    with st.spinner("Running Enrichr …"):
                        _enriched = _cached_lincs_enrichment(
                            tuple(_up_e[:50]), tuple(_down_e[:50])
                        )
                    _ec1, _ec2 = st.columns(2)
                    for _col, _dir, _label in [
                        (_ec1, "up",   "Genes up on KO — pathway enrichment"),
                        (_ec2, "down", "Genes down on KO — pathway enrichment"),
                    ]:
                        with _col:
                            _erows = _enriched.get(_dir, [])
                            _efig = _enrichr_dotplot(_erows, _label)
                            if _efig:
                                st.plotly_chart(_efig, use_container_width=True)
                            else:
                                st.info("No enrichment results returned from Enrichr.")

            # ── All chains — raw evidence ─────────────────────────────────────
            with st.expander("All chains — detailed evidence table"):
                _df_ch = pd.DataFrame(_display_chains)[[
                    "gene", "pathway", "other_pathways", "disease", "drug", "drug_moa",
                    "phase", "chain_score"
                ]].rename(columns={
                    "gene": "Gene", "pathway": "Pathway", "other_pathways": "Also via",
                    "disease": "Disease", "drug": "Drug", "drug_moa": "Mechanism",
                    "phase": "Phase", "chain_score": "Evidence Score",
                })
                _df_ch["Also via"] = _df_ch["Also via"].map("; ".join)
                _df_ch["Phase"] = _df_ch["Phase"].map(
                    lambda p: PHASE_LABEL.get(str(p), p or "—")
                )
                st.dataframe(
                    _apply_grad(_df_ch, "Evidence Score", "blues"),
                    use_container_width=True, hide_index=True,
                )

# ══════════════════════════════════════════════════════════════════════════════
# Tab 6 — How It Works
# ══════════════════════════════════════════════════════════════════════════════

_HOW_IT_WORKS_HTML = """
<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<style>
  * { box-sizing: border-box; margin: 0; padding: 0; }
  body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: #0F172A;
    color: #CBD5E1;
    padding: 28px 32px 40px;
  }

  h2 {
    font-size: 1.25rem;
    font-weight: 700;
    color: #F1F5F9;
    margin-bottom: 6px;
  }
  .subtitle {
    font-size: 0.88rem;
    color: #64748B;
    margin-bottom: 28px;
  }

  /* ── Tree layout ────────────────────────────────── */
  .tree { display: flex; flex-direction: column; gap: 0; }
  .stage { display: flex; align-items: flex-start; gap: 0; }

  /* Vertical spine */
  .spine {
    display: flex;
    flex-direction: column;
    align-items: center;
    width: 40px;
    flex-shrink: 0;
  }
  .dot {
    width: 14px; height: 14px;
    border-radius: 50%;
    flex-shrink: 0;
    margin-top: 14px;
  }
  .line {
    width: 2px;
    flex: 1;
    min-height: 20px;
    background: #334155;
  }

  /* Stage card */
  .card {
    background: #1E293B;
    border: 1px solid #334155;
    border-radius: 10px;
    padding: 14px 18px;
    margin: 6px 0 6px 12px;
    flex: 1;
    box-shadow: 0 2px 8px rgba(0,0,0,0.4);
  }
  .card-title {
    font-size: 0.95rem;
    font-weight: 700;
    color: #F1F5F9;
    display: flex;
    align-items: center;
    gap: 8px;
    margin-bottom: 4px;
  }
  .card-title .badge {
    font-size: 0.68rem;
    font-weight: 600;
    padding: 2px 8px;
    border-radius: 20px;
    letter-spacing: 0.04em;
    text-transform: uppercase;
  }
  .badge-local  { background: #14532D; color: #4ADE80; }
  .badge-api    { background: #1E3A5F; color: #60A5FA; }
  .badge-llm    { background: #2D1B55; color: #C084FC; }
  .badge-cache  { background: #4A2D0A; color: #FCD34D; }
  .badge-db     { background: #4A1515; color: #F87171; }

  .card-desc {
    font-size: 0.82rem;
    color: #94A3B8;
    line-height: 1.55;
    margin-bottom: 8px;
  }

  /* Child agents grid */
  .agents {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(210px, 1fr));
    gap: 8px;
    margin-top: 8px;
  }
  .agent {
    background: #263548;
    border: 1px solid #334155;
    border-radius: 8px;
    padding: 9px 12px;
  }
  .agent-name {
    font-size: 0.82rem;
    font-weight: 600;
    color: #E2E8F0;
    margin-bottom: 3px;
  }
  .agent-detail {
    font-size: 0.76rem;
    color: #64748B;
    line-height: 1.45;
  }
  .agent-source {
    display: inline-block;
    margin-top: 4px;
    font-size: 0.70rem;
    font-weight: 600;
    color: #818CF8;
    background: #1E1B4B;
    border-radius: 4px;
    padding: 1px 6px;
  }

  /* KG sub-steps */
  .kg-steps { display: flex; flex-direction: column; gap: 6px; margin-top: 8px; }
  .kg-step {
    display: flex; align-items: flex-start; gap: 8px;
    background: #263548;
    border: 1px solid #334155;
    border-radius: 8px;
    padding: 9px 12px;
  }
  .kg-step-icon { font-size: 1.1rem; flex-shrink: 0; margin-top: 1px; }
  .kg-step-text { font-size: 0.80rem; color: #94A3B8; line-height: 1.5; }
  .kg-step-text strong { color: #E2E8F0; font-size: 0.82rem; }

  /* Output row */
  .tabs-grid {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(155px, 1fr));
    gap: 8px;
    margin-top: 8px;
  }
  .tab-chip {
    background: #263548;
    border: 1px solid #334155;
    border-radius: 8px;
    padding: 8px 12px;
    font-size: 0.80rem;
    color: #CBD5E1;
    font-weight: 500;
    text-align: center;
  }
  .tab-chip span { display: block; font-size: 0.70rem; color: #475569; margin-top: 2px; }

  /* Colour dots per stage */
  .dot-input    { background: #818CF8; }
  .dot-id       { background: #38BDF8; }
  .dot-agents   { background: #34D399; }
  .dot-kg       { background: #FBBF24; }
  .dot-llm      { background: #C084FC; }
  .dot-output   { background: #64748B; }
</style>
</head>
<body>

<h2>Agent Pipeline</h2>
<p class="subtitle">
  What happens under the hood when you enter a gene symbol — step by step, in order of execution.
</p>

<div class="tree">

  <!-- ── Stage 0: Input ───────────────────────────────────────────── -->
  <div class="stage">
    <div class="spine">
      <div class="dot dot-input"></div>
      <div class="line"></div>
    </div>
    <div class="card">
      <div class="card-title">
        Gene Symbol Input
        <span class="badge badge-cache">User</span>
      </div>
      <div class="card-desc">
        You type a HGNC gene symbol (e.g. <strong>PDE4B</strong>, <strong>EGFR</strong>, <strong>BRCA1</strong>).
        The query is cached for the session — subsequent re-runs skip all API calls and return instantly.
      </div>
    </div>
  </div>

  <!-- ── Stage 1: ID Harmonization ──────────────────────────────── -->
  <div class="stage">
    <div class="spine">
      <div class="dot dot-id"></div>
      <div class="line"></div>
    </div>
    <div class="card">
      <div class="card-title">
        Step 1 — ID Harmonization &amp; Alias Resolution
        <span class="badge badge-api">API · Blocking</span>
      </div>
      <div class="card-desc">
        Must complete before any downstream agent runs.
        Resolves the input into canonical identifiers, with a two-pass fallback for
        non-standard inputs (aliases, isoform notation, mixed case).
      </div>
      <div class="agents">
        <div class="agent">
          <div class="agent-name">Symbol → Ensembl + Entrez</div>
          <div class="agent-detail">
            Queries MyGene.info using <em>symbol, alias, Ensembl, Entrez</em> scopes simultaneously.
            Returns Ensembl ID (for Open Targets) and Entrez ID (for Reactome + DGIdb).
          </div>
          <span class="agent-source">MyGene.info REST</span>
        </div>
        <div class="agent">
          <div class="agent-name">Alias Fallback</div>
          <div class="agent-detail">
            If no Ensembl ID is returned, retries with the uppercase form, then strips
            isoform suffixes (e.g. <strong>OCT4A → OCT4 → POU5F1</strong>).
            A blue banner in the dashboard flags when an alias was used.
          </div>
          <span class="agent-source">MyGene.info REST · local logic</span>
        </div>
      </div>
    </div>
  </div>

  <!-- ── Stage 2: Concurrent Agents ─────────────────────────────── -->
  <div class="stage">
    <div class="spine">
      <div class="dot dot-agents"></div>
      <div class="line"></div>
    </div>
    <div class="card">
      <div class="card-title">
        Step 2 — Data Agents
        <span class="badge badge-api">5 agents · Parallel</span>
      </div>
      <div class="card-desc">
        All five agents run concurrently in a thread pool. Each is independent — a failure in one
        does not block the others. Results are merged into a single dossier object.
      </div>
      <div class="agents">
        <div class="agent">
          <div class="agent-name">Disease &amp; Drug Agent</div>
          <div class="agent-detail">
            Top 50 disease associations (by evidence score) and all clinical-stage
            drug candidates with their mechanism of action and lead indication.
          </div>
          <span class="agent-source">Open Targets GraphQL</span>
        </div>
        <div class="agent">
          <div class="agent-name">Pathway Agent</div>
          <div class="agent-detail">
            Reactome pathway memberships resolved via Entrez ID — no API call,
            looked up against a local parquet table built at setup time.
          </div>
          <span class="agent-source">Local parquet · Reactome</span>
        </div>
        <div class="agent">
          <div class="agent-name">Drug Mechanism Agent</div>
          <div class="agent-detail">
            Known drug–target interactions with interaction type (inhibitor,
            agonist, etc.) and approval status from ChEMBL + DGIdb.
          </div>
          <span class="agent-source">ChEMBL REST + DGIdb parquet</span>
        </div>
        <div class="agent">
          <div class="agent-name">Perturbation Agent</div>
          <div class="agent-detail">
            Three independent tiers: (1) Reactome membership, (2) OmniPath
            causal signaling edges, (3) LINCS L1000 consensus KO signature
            — top 15 up- and down-regulated genes on knockdown.
          </div>
          <span class="agent-source">Local parquet · OmniPath · SigCom LINCS</span>
        </div>
        <div class="agent">
          <div class="agent-name">Expression Agent</div>
          <div class="agent-detail">
            Four expression layers: bulk RNA (GTEx v11 median TPM, 68 tissues),
            protein IHC (HPA tissue atlas), mass spectrometry protein
            abundance (HPA MS), and single-cell RNA (PanglaoDB cell types).
          </div>
          <span class="agent-source">GTEx · HPA · PanglaoDB · local parquets</span>
        </div>
      </div>
    </div>
  </div>

  <!-- ── Stage 3: Knowledge Graph ───────────────────────────────── -->
  <div class="stage">
    <div class="spine">
      <div class="dot dot-kg"></div>
      <div class="line"></div>
    </div>
    <div class="card">
      <div class="card-title">
        Step 3 — Knowledge Graph Queries
        <span class="badge badge-db">DuckDB · Local + On-demand</span>
      </div>
      <div class="card-desc">
        A DuckDB knowledge graph (~2.0 M edges, 66 k nodes) backed by parquet files.
        Edges from Open Targets (genome-wide), DGIdb, Reactome, GTEx, HPA, and OmniPath — scored and typed at build time.
        Works for <strong>any gene</strong>, not just a fixed seed list.
      </div>
      <div class="kg-steps">
        <div class="kg-step">
          <div class="kg-step-icon">⚡</div>
          <div class="kg-step-text">
            <strong>On-demand KG Extension</strong><br>
            If the queried gene has no Open Targets disease edges in the graph, the system
            fetches them live from Open Targets (top 50 disease associations + drug candidates),
            appends the new edges and nodes to the parquet files, and proceeds.
            DGIdb, Reactome, GTEx, HPA edges are already present for all genes in those databases —
            only the Open Targets slice needs fetching. Adds ~5 s on the first query for that gene;
            subsequent queries use the persisted parquet.
          </div>
        </div>
        <div class="kg-step">
          <div class="kg-step-icon">🔗</div>
          <div class="kg-step-text">
            <strong>Mechanistic Chain Extraction</strong><br>
            Takes the top-K pathways and diseases for the gene and the drugs that act on it,
            and keeps only chains where every link is a real graph edge
            (pathway implicated in the disease, drug indicated for it).
            Each chain is scored as the log-sum of its link scores, with clinical-stage
            weights (Approved = 1.0, Phase III = 0.8 …) so approved drugs outrank early-stage ones.
            Each drug appears once per disease, through its best-scoring pathway, and at most
            2 drugs are kept per disease so no single indication dominates.
            Output: <em>Gene → Pathway → Disease → Drug</em> chains.
          </div>
        </div>
        <div class="kg-step">
          <div class="kg-step-icon">📊</div>
          <div class="kg-step-text">
            <strong>KG Summary Statistics</strong><br>
            Counts of associated diseases, drug candidates, and pathway memberships
            shown as headline metrics in the Mechanistic Insight tab.
          </div>
        </div>
      </div>
    </div>
  </div>

  <!-- ── Stage 4: AI Synthesis ───────────────────────────────────── -->
  <div class="stage">
    <div class="spine">
      <div class="dot dot-llm"></div>
      <div class="line"></div>
    </div>
    <div class="card">
      <div class="card-title">
        Step 4 — AI Synthesis
        <span class="badge badge-llm">Groq · Optional</span>
      </div>
      <div class="card-desc">
        Requires a Groq API key (default loaded from <code>.env</code>; overridable in the sidebar).
        Skipped silently if no key is set or data is absent. Results are cached for 1 hour per
        gene + key combination — tab switches never re-fire the API.
        Two independent narrative calls are made via the Groq REST endpoint (no SDK required):
      </div>
      <div class="agents">
        <div class="agent">
          <div class="agent-name">Executive Summary</div>
          <div class="agent-detail">
            Sends a token-compressed dossier snapshot (top diseases, drugs, pathways,
            perturbation summary) to <strong>{GROQ_MODEL}</strong>.
            Returns a 3-paragraph plain-English target overview shown on the Target Profile tab.
            Grounded: model is instructed to report only data present in the input, not fill from prior knowledge.
          </div>
          <span class="agent-source">Groq REST · {GROQ_MODEL}</span>
        </div>
        <div class="agent">
          <div class="agent-name">Holistic Integrated Analysis</div>
          <div class="agent-detail">
            Sends all available data layers in one prompt: diseases, drugs, pathways, KG chains,
            LINCS knockdown signature (up/down genes), OmniPath causal interactions, and tissue
            expression context. Returns a structured 5-section analysis —
            <em>Biological Context · Disease Landscape · Drug Landscape ·
            Mechanistic Connections · Therapeutic Opportunity</em> — shown on the Mechanistic Insight tab.
            Grounded: model is explicitly prohibited from inventing names or mechanisms absent from the data.
          </div>
          <span class="agent-source">Groq REST · {GROQ_MODEL}</span>
        </div>
      </div>
    </div>
  </div>

  <!-- ── Stage 5: Output tabs ────────────────────────────────────── -->
  <div class="stage">
    <div class="spine">
      <div class="dot dot-output"></div>
    </div>
    <div class="card">
      <div class="card-title">
        Output — Dashboard Tabs
        <span class="badge badge-cache">Streamlit · Cached 1 h</span>
      </div>
      <div class="card-desc">
        All six data tabs are rendered in a single pass from the assembled dossier.
        Results are cached for 1 hour per gene per session.
      </div>
      <div class="tabs-grid">
        <div class="tab-chip">Target Profile<span>Identity · metrics · AI narrative</span></div>
        <div class="tab-chip">Clinical Evidence<span>Diseases · drugs · ChEMBL</span></div>
        <div class="tab-chip">Expression Atlas<span>GTEx · HPA · scRNA · MS</span></div>
        <div class="tab-chip">Biology<span>Reactome · OmniPath · LINCS</span></div>
        <div class="tab-chip">Mechanistic Insight<span>Holistic AI · Sankey · drug pipeline · LINCS</span></div>
        <div class="tab-chip">How It Works<span>Agent pipeline · data sources</span></div>
      </div>
    </div>
  </div>

</div>
</body>
</html>
"""

with tab6:
    st.components.v1.html(
        _HOW_IT_WORKS_HTML.replace("{GROQ_MODEL}", config.GROQ_MODEL),
        height=1700, scrolling=True,
    )
