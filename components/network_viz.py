"""
KG visualisation components using pyvis + vis.js.
Rendered in Streamlit via components.html — no Streamlit version dependency.

render_kg_network    — generic KG subgraph (gene neighbourhood)
render_chain_network — therapeutic chain network: Gene → Pathway → Disease → Drug
"""
import networkx as nx
import streamlit.components.v1 as components
from graph.schema import NODE_COLORS

_EDGE_COLORS = {
    "inhibits":         "#EF4444",
    "targets":          "#EF4444",
    "activates":        "#10B981",
    "associated_with":  "#F59E0B",
    "participates_in":  "#6366F1",
    "implicated_in":    "#9333EA",
    "indicated_for":    "#F59E0B",
    "interacts_with":   "#94A3B8",
    "expressed_in":     "#56B4E9",
    "ko_upregulates":   "#FB923C",
    "ko_downregulates": "#60A5FA",
}

_EDGE_DASH = {
    "interacts_with",
    "ko_upregulates",
    "ko_downregulates",
    "implicated_in",
}


def render_kg_network(G: nx.DiGraph, height: int = 550) -> None:
    """
    Render a curated KG subgraph as an interactive vis.js network.
    Caps at 40 nodes for readability; sizes nodes by degree.
    """
    try:
        from pyvis.network import Network
    except ImportError:
        components.html(
            "<p style='color:#6B7280;font-size:0.85rem'>pyvis not installed — "
            "run <code>pip install pyvis</code> to enable this view.</p>",
            height=60,
        )
        return

    if G.number_of_nodes() == 0:
        components.html(
            "<p style='color:#6B7280;font-size:0.85rem'>No graph data available.</p>",
            height=60,
        )
        return

    # Trim to 40 nodes: keep highest-degree + always keep the query gene (degree 0 excluded)
    if G.number_of_nodes() > 40:
        degree_sorted = sorted(G.degree(), key=lambda x: x[1], reverse=True)
        keep = {n for n, _ in degree_sorted[:40]}
        G = G.subgraph(keep).copy()

    net = Network(
        height=f"{height}px",
        width="100%",
        directed=True,
        bgcolor="#1E293B",
        font_color="#CBD5E1",
    )

    max_deg = max((d for _, d in G.degree()), default=1)

    for node_id, attrs in G.nodes(data=True):
        ntype = attrs.get("node_type", "gene")
        name  = attrs.get("name", node_id)
        deg   = G.degree(node_id)
        size  = 12 + (deg / max_deg) * 28    # 12–40 px

        net.add_node(
            node_id,
            label=name[:28],
            title=f"<b>{name}</b><br>Type: {ntype}<br>Connections: {deg}",
            color=NODE_COLORS.get(ntype, "#888888"),
            size=size,
            font={"size": 10, "face": "Inter, sans-serif"},
            borderWidth=1.5,
            borderWidthSelected=3,
        )

    for u, v, attrs in G.edges(data=True):
        etype  = attrs.get("edge_type", "")
        weight = float(attrs.get("weight", 0.5))
        net.add_edge(
            u, v,
            title=etype,
            color=_EDGE_COLORS.get(etype, "#94A3B8"),
            width=1 + weight * 2,
            dashes=etype in _EDGE_DASH,
            arrows="to",
        )

    net.set_options("""
    {
      "physics": {
        "barnesHut": {
          "gravitationalConstant": -6000,
          "springLength": 120,
          "springConstant": 0.04
        },
        "stabilization": { "iterations": 80, "fit": true }
      },
      "interaction": { "tooltipDelay": 150, "hover": true }
    }
    """)

    html = net.generate_html()
    components.html(html, height=height + 20, scrolling=False)


# ── Therapeutic chain network ─────────────────────────────────────────────────

_CHAIN_COLORS = {
    "gene":     "#3B82F6",   # blue
    "pathway":  "#8B5CF6",   # violet
    "disease":  "#EF4444",   # red
    "drug":     "#10B981",   # green
    "drug_shared": "#F59E0B",  # amber — drug used across multiple diseases
}

_CHAIN_SIZES = {
    "gene": 42, "pathway": 28, "disease": 22, "drug": 18, "drug_shared": 26,
}


def render_chain_network(gene: str, chains: list, height: int = 580, top_k: int = 5) -> None:
    """
    Renders a four-layer therapeutic network built from mechanistic chains:
      Gene → Pathway → Disease → Drug

    Drugs that appear across two or more diseases are highlighted in amber
    to surface shared-indication or repurposing opportunities.
    """
    try:
        from pyvis.network import Network
    except ImportError:
        components.html(
            "<p style='color:#6B7280;font-size:0.85rem'>pyvis not installed — "
            "run <code>pip install pyvis</code> to enable this view.</p>",
            height=60,
        )
        return

    if not chains:
        components.html(
            "<p style='color:#6B7280;font-size:0.85rem'>No chain data available.</p>",
            height=60,
        )
        return

    # ── Pre-compute which drugs appear in multiple diseases ───────────────────
    drug_diseases: dict[str, set] = {}
    for c in chains:
        d, dr = c.get("disease", ""), c.get("drug", "")
        if d and dr:
            drug_diseases.setdefault(dr, set()).add(d)
    shared_drugs = {dr for dr, ds in drug_diseases.items() if len(ds) > 1}

    # ── Build directed graph from top chains (cap for readability) ────────────
    # Sort by chain_score descending; keep enough to show meaningful structure
    top_chains = sorted(chains, key=lambda c: c.get("chain_score", 0), reverse=True)

    # Adaptive cap: aim for ≤50 nodes total
    G = nx.DiGraph()
    G.add_node(gene, node_type="gene", name=gene, layer=0)

    seen_edges: set = set()
    for c in top_chains:
        pw  = c.get("pathway", "")
        dis = c.get("disease", "")
        dr  = c.get("drug", "")
        ph  = str(c.get("phase", ""))
        moa = c.get("drug_moa", "") or ""

        if not (pw and dis and dr):
            continue

        if G.number_of_nodes() > max(55, top_k * 4 + 5):
            break

        ntype_drug = "drug_shared" if dr in shared_drugs else "drug"

        for nid, ntype, layer in [(pw, "pathway", 1), (dis, "disease", 2), (dr, ntype_drug, 3)]:
            if not G.has_node(nid):
                shared_hint = (
                    f"<br><b>Shared across {len(drug_diseases.get(nid, []))} diseases</b>"
                    if ntype_drug == "drug_shared" and nid == dr else ""
                )
                G.add_node(nid, node_type=ntype, name=nid, layer=layer,
                           shared_hint=shared_hint)

        for u, v, etype in [
            (gene, pw,  "participates_in"),
            (pw,   dis, "implicated_in"),
            (dis,  dr,  "indicated_for"),
        ]:
            if (u, v) not in seen_edges:
                seen_edges.add((u, v))
                G.add_edge(u, v, edge_type=etype,
                           weight=float(c.get("chain_score", 0.5)))

    # ── Render ────────────────────────────────────────────────────────────────
    net = Network(
        height=f"{height}px", width="100%",
        directed=True, bgcolor="#1E293B", font_color="#CBD5E1",
    )

    for node_id, attrs in G.nodes(data=True):
        ntype  = attrs.get("node_type", "gene")
        name   = attrs.get("name", node_id)
        color  = _CHAIN_COLORS.get(ntype, "#888888")
        size   = _CHAIN_SIZES.get(ntype, 18)
        shared = attrs.get("shared_hint", "")
        is_shared_drug = ntype == "drug_shared"

        tooltip = (
            f"<b>{name[:60]}</b><br>"
            f"Type: {ntype.replace('_shared', '')} "
            + (f"{'★ multi-indication' if is_shared_drug else ''}" )
            + shared
        )

        net.add_node(
            node_id,
            label=name[:30],
            title=tooltip,
            color={
                "background": color,
                "border": "#F59E0B" if is_shared_drug else "#334155",
                "highlight": {"background": color, "border": "#60A5FA"},
            },
            size=size,
            font={"size": 10 if ntype not in ("gene",) else 13,
                  "face": "Inter, sans-serif",
                  "color": "#CBD5E1"},
            borderWidth=3 if is_shared_drug else 1,
            borderWidthSelected=4,
            shadow=is_shared_drug,
        )

    _etype_colors = {
        "participates_in": "#8B5CF6",
        "implicated_in":   "#EF4444",
        "indicated_for":   "#10B981",
    }
    for u, v, attrs in G.edges(data=True):
        etype  = attrs.get("edge_type", "")
        weight = float(attrs.get("weight", 0.5))
        net.add_edge(
            u, v,
            title=etype.replace("_", " "),
            color=_etype_colors.get(etype, "#94A3B8"),
            width=1 + weight * 1.5,
            arrows="to",
        )

    net.set_options("""
    {
      "layout": { "hierarchical": { "enabled": false } },
      "physics": {
        "barnesHut": {
          "gravitationalConstant": -8000,
          "centralGravity": 0.3,
          "springLength": 140,
          "springConstant": 0.04,
          "damping": 0.09
        },
        "stabilization": { "iterations": 120, "fit": true }
      },
      "interaction": { "tooltipDelay": 100, "hover": true, "navigationButtons": true }
    }
    """)

    html = net.generate_html()
    components.html(html, height=height + 20, scrolling=False)
