"""
Gene Target Knowledge Graph Dashboard — 5-tab Streamlit app.

Run from gene_agent/:
    streamlit run kg_dashboard.py --server.port 8502

Requires nodes.parquet + edges.parquet built by:
    python ingestion/build_graph.py
"""
import os, sys, json, tempfile
import streamlit as st
import pandas as pd
import plotly.graph_objects as go
import plotly.express as px

sys.path.insert(0, os.path.dirname(__file__))
import config
from graph.loader  import load_subgraph, gene_stats, kg_available, _con
from graph.chains  import extract_chains, compute_top_stats
from graph.summarize import generate_narrative
from graph.schema  import NODE_COLORS, SEED_GENES
from agents.harmonizer import run as harmonize
from agents.expression import fetch as fetch_expression

st.set_page_config(
    page_title="Gene Target KG",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Sidebar ────────────────────────────────────────────────────────────────────

with st.sidebar:
    st.title("🔬 Gene Target KG")
    st.caption("Knowledge graph · mechanistic chains · network view")

    gene_input = st.text_input("Gene symbol", placeholder="e.g. EGFR").strip().upper()

    st.markdown("**Quick examples**")
    cols = st.columns(4)
    for i, g in enumerate(["EGFR", "KRAS", "TP53", "BRAF"]):
        if cols[i % 4].button(g, key=f"btn_{g}"):
            gene_input = g

    st.divider()
    min_evidence = st.slider("Min evidence score (hop 2)", 0.1, 0.9, 0.3, 0.05)
    max_nodes    = st.slider("Max subgraph nodes", 20, 120, 80, 10)

    st.divider()
    if not kg_available():
        st.error("Knowledge graph not built.\nRun:\n```\npython ingestion/build_graph.py\n```")
    else:
        from graph.loader import EDGES_PQ, NODES_PQ
        import duckdb as _ddb
        _c = _ddb.connect()
        n_edges = _c.execute(f"SELECT count(*) FROM '{EDGES_PQ}'").fetchone()[0]
        n_nodes = _c.execute(f"SELECT count(*) FROM '{NODES_PQ}'").fetchone()[0]
        st.metric("Nodes", f"{n_nodes:,}")
        st.metric("Edges", f"{n_edges:,}")

# ── Landing ────────────────────────────────────────────────────────────────────

if not gene_input:
    st.markdown("## Gene Target Knowledge Graph")
    st.info("Enter a gene symbol in the sidebar to begin.")

    if kg_available():
        st.markdown("### Edge type distribution")
        from graph.loader import EDGES_PQ
        import duckdb as _ddb
        _c = _ddb.connect()
        df_dist = _c.execute(
            f"SELECT edge_type, source_db, count(*) n FROM '{EDGES_PQ}' GROUP BY 1,2 ORDER BY 3 DESC LIMIT 20"
        ).df()
        st.dataframe(df_dist, use_container_width=True, hide_index=True)
    st.stop()

# ── Harmonize gene ─────────────────────────────────────────────────────────────

@st.cache_data(ttl=3600, show_spinner=False)
def _harmonize(symbol: str) -> dict:
    try:
        return harmonize(symbol)
    except Exception:
        return {"symbol": symbol, "ensembl_id": "", "entrez_id": "", "uniprot_id": ""}

with st.spinner(f"Resolving {gene_input} ..."):
    ids = _harmonize(gene_input)

ensembl_id = ids.get("ensembl_id", "")
display_name = ids.get("symbol", gene_input) or gene_input

st.markdown(f"## {display_name}")
id_cols = st.columns(4)
id_cols[0].caption(f"**Ensembl** {ensembl_id or '—'}")
id_cols[1].caption(f"**Entrez**  {ids.get('entrez_id','—')}")
id_cols[2].caption(f"**UniProt** {ids.get('uniprot_id','—')}")

if not kg_available():
    st.warning("Knowledge graph not yet built. Run `python ingestion/build_graph.py` first.")
    st.stop()

# ── Cache-wrapped heavy queries ────────────────────────────────────────────────

@st.cache_data(ttl=3600, show_spinner=False)
def _get_stats(gene_id: str) -> dict:
    return compute_top_stats(gene_id)

@st.cache_data(ttl=3600, show_spinner=False)
def _get_chains(gene_id: str) -> list:
    return extract_chains(gene_id)

@st.cache_data(ttl=3600, show_spinner=False)
def _get_subgraph_data(gene_id: str, min_ev: float, max_n: int):
    """Return serialisable subgraph data (nodes list, edges list) for vis."""
    G = load_subgraph(gene_id, max_hops=2, min_evidence=min_ev, max_nodes=max_n)
    nodes_out = [
        {"id": n, "label": G.nodes[n].get("name", n)[:25],
         "node_type": G.nodes[n].get("node_type", "gene"),
         "color": G.nodes[n].get("color", "#888888")}
        for n in G.nodes
    ]
    edges_out = [
        {"source": u, "target": v,
         "edge_type": G[u][v].get("edge_type", ""),
         "weight": G[u][v].get("weight", 0.5)}
        for u, v in G.edges
    ]
    return nodes_out, edges_out, G.number_of_nodes(), G.number_of_edges()

@st.cache_data(ttl=3600, show_spinner=False)
def _get_expression(ensembl_id: str, symbol: str) -> dict:
    return fetch_expression(ensembl_id, symbol)

with st.spinner("Loading KG data ..."):
    stats  = _get_stats(display_name)
    chains = _get_chains(display_name)
    sg_nodes, sg_edges, n_nodes_total, n_edges_total = _get_subgraph_data(
        display_name, min_evidence, max_nodes
    )

# ── Tabs ───────────────────────────────────────────────────────────────────────

tab_summary, tab_chains, tab_network, tab_expression, tab_evidence = st.tabs(
    ["Summary", "Chains", "Network", "Expression", "Evidence"]
)

# ── Tab 1: Summary ─────────────────────────────────────────────────────────────

with tab_summary:
    # Metric cards
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Diseases",  stats.get("disease_count", 0))
    m2.metric("Drugs",     stats.get("drug_count",    0))
    m3.metric("Pathways",  stats.get("pathway_count", 0))
    m4.metric("Chains",    len(chains))

    # LLM narrative
    st.markdown("### Narrative")
    if chains or stats.get("top_drugs"):
        with st.spinner("Generating narrative ..."):
            narrative = generate_narrative(display_name, chains, stats)
        st.info(narrative)
    else:
        st.warning(f"{display_name} not found in knowledge graph. "
                   "Add it to SEED_GENES in graph/schema.py and re-run ingestion.")

    col_l, col_r = st.columns(2)

    with col_l:
        st.markdown("#### Top diseases")
        top_dis = stats.get("top_diseases", [])
        if top_dis:
            df_dis = pd.DataFrame(top_dis)[["disease_name", "score"]].rename(
                columns={"disease_name": "Disease", "score": "Score"}
            )
            st.dataframe(df_dis, use_container_width=True, hide_index=True)
        else:
            st.caption("None in KG")

    with col_r:
        st.markdown("#### Top drugs")
        top_dr = stats.get("top_drugs", [])
        if top_dr:
            df_dr = pd.DataFrame(top_dr)
            show_cols = [c for c in ["drug_name", "moa", "phase", "score"] if c in df_dr.columns]
            st.dataframe(df_dr[show_cols].rename(
                columns={"drug_name": "Drug", "moa": "MOA", "phase": "Phase", "score": "Score"}
            ), use_container_width=True, hide_index=True)
        else:
            st.caption("None in KG")

    st.markdown("#### Top pathways")
    top_pw = stats.get("top_pathways", [])
    if top_pw:
        df_pw = pd.DataFrame(top_pw)[["pathway_name", "score"]].rename(
            columns={"pathway_name": "Pathway", "score": "Score"}
        )
        st.dataframe(df_pw, use_container_width=True, hide_index=True)
    else:
        st.caption("None in KG")


# ── Tab 2: Chains (hero tab) ───────────────────────────────────────────────────

def _render_chain(chain: dict) -> go.Figure:
    """Horizontal node-link diagram for one mechanistic chain."""
    labels = [chain["gene"], chain["pathway"], chain["disease"], chain["drug"]]
    colors = [NODE_COLORS["gene"], NODE_COLORS["pathway"],
              NODE_COLORS["disease"], NODE_COLORS["drug"]]
    x = [0, 1, 2, 3]
    y = [0, 0, 0, 0]

    fig = go.Figure()
    for i in range(len(x) - 1):
        fig.add_annotation(
            ax=x[i], ay=y[i], x=x[i+1], y=y[i+1],
            axref="x", ayref="y", xref="x", yref="y",
            arrowhead=2, arrowcolor="#CCCCCC", arrowwidth=2,
        )
    fig.add_trace(go.Scatter(
        x=x, y=y, mode="markers+text",
        marker=dict(size=52, color=colors, line=dict(width=2, color="white")),
        text=labels, textposition="bottom center",
        textfont=dict(size=11),
        hovertext=["Gene", "Pathway", "Disease", "Drug"],
    ))
    fig.update_layout(
        height=160,
        margin=dict(l=20, r=20, t=10, b=50),
        xaxis=dict(visible=False, range=[-0.4, 3.4]),
        yaxis=dict(visible=False, range=[-0.6, 0.6]),
        plot_bgcolor="rgba(0,0,0,0)",
        paper_bgcolor="rgba(0,0,0,0)",
        showlegend=False,
    )
    return fig

with tab_chains:
    if not chains:
        st.info("No chains found. The gene may not have disease + pathway + drug edges in the KG.")
    else:
        st.caption(
            f"Top mechanistic chains for **{display_name}** — "
            "ranked by log-sum of evidence scores  |  "
            "Colors: gene (blue) · pathway (green) · disease (orange) · drug (red)"
        )
        for i, chain in enumerate(chains[:7]):
            col_chart, col_meta = st.columns([3, 1])
            with col_chart:
                st.plotly_chart(_render_chain(chain), use_container_width=True, key=f"chain_{i}")
            with col_meta:
                st.markdown(f"**Drug MOA**  \n{chain['drug_moa'] or '—'}")
                st.markdown(f"**Phase**  \n{chain['phase'] or '—'}")
                st.markdown(f"**Score**  \n{chain['chain_score']:.3f}")
            st.divider()

        st.caption(f"Showing top {min(7, len(chains))} of {len(chains)} chains")

        # Full chains table
        with st.expander("All chains (table)"):
            df_chains = pd.DataFrame(chains)
            show = [c for c in ["gene","pathway","disease","drug","drug_moa","phase","chain_score"]
                    if c in df_chains.columns]
            st.dataframe(df_chains[show], use_container_width=True, hide_index=True)


# ── Tab 3: Network ─────────────────────────────────────────────────────────────

def _pyvis_html(nodes_data: list, edges_data: list, gene_id: str) -> str:
    """Generate a self-contained pyvis HTML string for the subgraph."""
    try:
        from pyvis.network import Network
    except ImportError:
        return "<p>pyvis not installed — run <code>pip install pyvis</code></p>"

    net = Network(height="520px", width="100%", directed=True,
                  bgcolor="#0E1117", font_color="white", cdn_resources="in_line")
    net.barnes_hut(spring_length=120, spring_strength=0.04,
                   damping=0.09, central_gravity=0.3)

    for n in nodes_data:
        size = 28 if n["id"] == gene_id else 16
        net.add_node(
            n["id"],
            label=n["label"],
            color=n["color"],
            size=size,
            title=f"{n['node_type']}: {n['label']}",
            font={"size": 11},
        )

    for e in edges_data:
        net.add_edge(
            e["source"], e["target"],
            title=e["edge_type"],
            width=max(1, e["weight"] * 3),
            color="#555555",
            arrows="to",
        )

    net.set_options("""
    {
      "interaction": {"hover": true, "tooltipDelay": 100},
      "physics": {"stabilization": {"iterations": 100}}
    }
    """)
    return net.generate_html()


with tab_network:
    if not sg_nodes:
        st.info("No edges found in KG for this gene. Run ingestion to populate the graph.")
    else:
        # Legend
        leg_cols = st.columns(len(NODE_COLORS))
        for i, (ntype, color) in enumerate(NODE_COLORS.items()):
            leg_cols[i].markdown(
                f'<span style="background:{color};padding:2px 8px;border-radius:4px;'
                f'color:white;font-size:12px">{ntype}</span>',
                unsafe_allow_html=True,
            )
        st.caption(
            f"Showing {len(sg_nodes)} of {n_nodes_total} nodes · "
            f"{len(sg_edges)} edges · 2-hop subgraph · min evidence ≥ {min_evidence}"
        )

        html = _pyvis_html(sg_nodes, sg_edges, display_name)
        st.components.v1.html(html, height=540, scrolling=False)


# ── Tab 4: Expression ─────────────────────────────────────────────────────────

with tab_expression:
    if not ensembl_id:
        st.warning("Ensembl ID not resolved — expression data unavailable.")
    else:
        with st.spinner("Loading expression data ..."):
            expr = _get_expression(ensembl_id, display_name)

        # ── RNA (GTEx bulk) ────────────────────────────────────────────────────
        st.markdown("### RNA expression — GTEx bulk (median TPM)")
        gtex = expr.get("tissue", [])
        if gtex:
            df_gtex = pd.DataFrame(gtex).rename(columns={"rna_tpm": "TPM"})
            df_gtex_sorted = df_gtex.sort_values("TPM", ascending=True).tail(25)
            fig_rna = px.bar(
                df_gtex_sorted, x="TPM", y="tissue", orientation="h",
                color="TPM", color_continuous_scale="Blues",
                height=420,
            )
            fig_rna.update_layout(coloraxis_showscale=False,
                                  margin=dict(l=0, r=0, t=10, b=10),
                                  paper_bgcolor="rgba(0,0,0,0)",
                                  plot_bgcolor="rgba(0,0,0,0)",
                                  font_color="white")
            st.plotly_chart(fig_rna, use_container_width=True)
        else:
            st.caption("GTEx parquet not loaded.")

        # ── Protein IHC + MS side-by-side ─────────────────────────────────────
        st.markdown("### Protein expression")
        col_ihc, col_ms = st.columns(2)

        with col_ihc:
            st.caption("HPA — IHC level")
            hpa = expr.get("protein", [])
            if hpa:
                df_hpa = pd.DataFrame(hpa)
                level_map = {"High": 3, "Medium": 2, "Low": 1}
                df_hpa["level_numeric"] = df_hpa["protein_level"].map(level_map).fillna(0)
                df_hpa_sorted = df_hpa.sort_values("level_numeric", ascending=True).tail(20)
                fig_ihc = px.bar(
                    df_hpa_sorted, x="level_numeric", y="tissue", orientation="h",
                    color="level_numeric", color_continuous_scale="Greens", height=380,
                )
                fig_ihc.update_layout(coloraxis_showscale=False,
                                      margin=dict(l=0, r=0, t=5, b=5),
                                      paper_bgcolor="rgba(0,0,0,0)",
                                      plot_bgcolor="rgba(0,0,0,0)",
                                      font_color="white")
                st.plotly_chart(fig_ihc, use_container_width=True)
            else:
                st.caption("HPA IHC parquet not loaded.")

        with col_ms:
            st.caption("HPA — Mass Spectrometry intensity")
            hpa_ms = expr.get("protein_ms", [])
            if hpa_ms:
                df_ms = pd.DataFrame(hpa_ms).sort_values("ms_intensity", ascending=True).tail(20)
                fig_ms = px.bar(
                    df_ms, x="ms_intensity", y="tissue", orientation="h",
                    color="ms_intensity", color_continuous_scale="Oranges", height=380,
                )
                fig_ms.update_layout(coloraxis_showscale=False,
                                     margin=dict(l=0, r=0, t=5, b=5),
                                     paper_bgcolor="rgba(0,0,0,0)",
                                     plot_bgcolor="rgba(0,0,0,0)",
                                     font_color="white")
                st.plotly_chart(fig_ms, use_container_width=True)
            else:
                st.caption("HPA MS parquet not loaded.")

        # ── Cell type (snRNA-seq) ──────────────────────────────────────────────
        st.markdown("### Cell type expression — GTEx snRNA-seq")
        ct = expr.get("cell_type", [])
        if ct:
            df_ct = pd.DataFrame(ct).sort_values("mean_expr", ascending=True).tail(20)
            fig_ct = px.bar(
                df_ct, x="mean_expr",
                y=df_ct["cell_type"] + "  (" + df_ct["tissue"] + ")",
                orientation="h",
                color="mean_expr", color_continuous_scale="Purples", height=440,
                labels={"y": "Cell type (tissue)", "mean_expr": "Mean expr"},
            )
            fig_ct.update_layout(coloraxis_showscale=False,
                                 margin=dict(l=0, r=0, t=5, b=5),
                                 paper_bgcolor="rgba(0,0,0,0)",
                                 plot_bgcolor="rgba(0,0,0,0)",
                                 font_color="white")
            st.plotly_chart(fig_ct, use_container_width=True)
        else:
            st.caption("snRNA-seq parquets not loaded.")


# ── Tab 5: Evidence ────────────────────────────────────────────────────────────

with tab_evidence:
    st.markdown("### Drugs")
    top_dr = stats.get("top_drugs", [])
    if top_dr:
        df_dr = pd.DataFrame(top_dr)
        rename = {"drug_name": "Drug", "moa": "MOA", "phase": "Phase",
                  "score": "Evidence", "drug_id": "ID"}
        show = [c for c in ["drug_name", "moa", "phase", "score"] if c in df_dr.columns]
        st.dataframe(
            df_dr[show].rename(columns=rename).sort_values("Evidence", ascending=False),
            use_container_width=True, hide_index=True,
        )
    else:
        st.caption("No drug edges for this gene in the KG.")

    st.markdown("### Diseases")
    top_dis = stats.get("top_diseases", [])
    if top_dis:
        df_dis = pd.DataFrame(top_dis)
        rename_d = {"disease_name": "Disease", "score": "Score", "disease_id": "ID"}
        show_d = [c for c in ["disease_name", "disease_id", "score"] if c in df_dis.columns]
        st.dataframe(
            df_dis[show_d].rename(columns=rename_d).sort_values("Score", ascending=False),
            use_container_width=True, hide_index=True,
        )
    else:
        st.caption("No disease edges for this gene in the KG.")

    st.markdown("### Raw edges (all types)")
    with st.expander("Show raw edge data"):
        if kg_available():
            con = _con()
            df_raw = con.execute(
                """SELECT source_id, source_type, edge_type, target_id, target_type,
                          evidence_score, source_db
                   FROM edges
                   WHERE source_id = ? OR target_id = ?
                   ORDER BY evidence_score DESC
                   LIMIT 200""",
                [display_name, display_name],
            ).df()
            con.close()
            st.dataframe(df_raw, use_container_width=True, hide_index=True)

    # Export button
    st.markdown("### Export")
    export_payload = {
        "gene":      display_name,
        "ensembl_id": ensembl_id,
        "stats":     stats,
        "chains":    chains,
    }
    st.download_button(
        "Download dossier (JSON)",
        data=json.dumps(export_payload, indent=2, default=str),
        file_name=f"{display_name}_kg_dossier.json",
        mime="application/json",
    )
