"""
Gene Target Intelligence Dashboard
Streamlit UI — run with: streamlit run dashboard.py
"""
import sys
import os
sys.path.insert(0, os.path.dirname(__file__))

import streamlit as st
import pandas as pd

from coordinator import assemble_target_dossier
from adk_agent import generate_narrative

st.set_page_config(
    page_title="Gene Target Intelligence",
    page_icon="🧬",
    layout="wide",
)

st.title("Gene Target Intelligence Agent")
st.caption(
    "Lightweight local pipeline · DuckDB parquet + REST APIs · "
    "Gemini synthesis · Phase 1–5 roadmap"
)

# ── Input ──────────────────────────────────────────────────────────────────────

col_input, col_examples = st.columns([3, 1])
with col_input:
    gene_query = st.text_input(
        "Gene symbol",
        placeholder="e.g. EGFR, KRAS, TP53",
        label_visibility="collapsed",
    )
with col_examples:
    st.write("Quick examples:")
    for example in ["EGFR", "KRAS", "TP53", "BRAF"]:
        if st.button(example, key=f"btn_{example}"):
            gene_query = example

run_btn = st.button("Generate Dossier", type="primary", use_container_width=True)

# ── Pipeline ───────────────────────────────────────────────────────────────────

if run_btn and gene_query:
    progress = st.progress(0, text="Harmonizing IDs…")

    with st.spinner(f"Assembling dossier for **{gene_query}**…"):
        try:
            full_dossier = assemble_target_dossier(gene_query)
            progress.progress(60, text="Generating narrative…")
        except Exception as e:
            st.error(f"Dossier assembly failed: {e}")
            st.stop()

    with st.spinner("Synthesizing AI narrative…"):
        try:
            narrative = generate_narrative(full_dossier)
            progress.progress(100, text="Done")
        except Exception as e:
            narrative = f"[Narrative generation failed: {e}]"
            progress.progress(100, text="Done (narrative error)")

    # ── Summary header ─────────────────────────────────────────────────────────
    st.divider()
    hcol1, hcol2, hcol3 = st.columns(3)
    hcol1.metric("Gene",       full_dossier.get("gene", gene_query))
    hcol2.metric("Ensembl ID", full_dossier.get("ensembl_id", "—"))
    hcol3.metric("Entrez ID",  full_dossier.get("entrez_id", "—"))

    st.subheader("Executive Synthesis")
    st.markdown(narrative)
    st.divider()

    # ── Tabs ───────────────────────────────────────────────────────────────────
    tab_overview, tab_pathways, tab_expression, tab_celltypes, tab_evidence = st.tabs([
        "Overview", "Pathways", "Expression", "Cell Types", "Evidence",
    ])

    # ─ Tab 1: Overview ─────────────────────────────────────────────────────────
    with tab_overview:
        c1, c2 = st.columns(2)

        with c1:
            st.markdown("### Diseases by evidence score")
            diseases = full_dossier.get("diseases", [])
            if diseases:
                df_d = pd.DataFrame(diseases)
                st.dataframe(df_d, use_container_width=True, hide_index=True)
                # Simple bar chart of top 10
                chart_data = df_d.head(10).set_index("name")["score"]
                st.bar_chart(chart_data)
            else:
                st.info("No disease associations found (check Ensembl ID resolution).")

        with c2:
            st.markdown("### Drugs by clinical phase")
            drugs = full_dossier.get("drugs", [])
            if drugs:
                df_drugs = pd.DataFrame(drugs)
                st.dataframe(df_drugs, use_container_width=True, hide_index=True)
            else:
                st.info("No drugs found.")

    # ─ Tab 2: Pathways ─────────────────────────────────────────────────────────
    with tab_pathways:
        c1, c2 = st.columns(2)

        with c1:
            st.markdown("### Reactome pathway membership (Tier 1)")
            pathway_data = full_dossier.get("pathway", [])
            if pathway_data:
                st.dataframe(pd.DataFrame(pathway_data), use_container_width=True, hide_index=True)
            else:
                st.info("No pathway data — local parquet may not be downloaded yet.")

        with c2:
            st.markdown("### Perturbation effects (all tiers)")
            pert = full_dossier.get("perturbation", [])
            if pert:
                df_pert = pd.DataFrame(pert)
                # Show tier 2 (OmniPath) rows prominently
                for tier, label in [(1, "Tier 1 — Reactome"), (2, "Tier 2 — OmniPath"), (3, "Tier 3 — LINCS")]:
                    sub = df_pert[df_pert["tier"] == tier] if "tier" in df_pert.columns else pd.DataFrame()
                    if not sub.empty:
                        st.markdown(f"**{label}** ({len(sub)} rows)")
                        st.dataframe(sub, use_container_width=True, hide_index=True)
            else:
                st.info("No perturbation data.")

        st.markdown("### Drug mechanism (ChEMBL + DGIdb)")
        drug_mech_data = full_dossier.get("drug_mech", [])
        if drug_mech_data:
            st.dataframe(pd.DataFrame(drug_mech_data), use_container_width=True, hide_index=True)
        else:
            st.info("No drug mechanism data.")

    # ─ Tab 3: Expression ───────────────────────────────────────────────────────
    with tab_expression:
        exp = full_dossier.get("expression", {})

        st.markdown("### Tissue RNA expression (GTEx v8 — median TPM)")
        gtex = exp.get("tissue", [])
        if gtex:
            df_gtex = pd.DataFrame(gtex)
            st.dataframe(df_gtex.head(30), use_container_width=True, hide_index=True)
            st.bar_chart(df_gtex.set_index("tissue")["rna_tpm"].head(20))
        else:
            st.info("GTEx parquet not loaded — run setup/download_data.sh first.")

        st.markdown("### Protein expression — IHC (Human Protein Atlas)")
        hpa = exp.get("protein", [])
        if hpa:
            st.dataframe(pd.DataFrame(hpa), use_container_width=True, hide_index=True)
        else:
            st.info("HPA IHC parquet not loaded — run setup/download_data.py first.")

        st.markdown("### Protein abundance — Mass Spectrometry (Human Protein Atlas)")
        hpa_ms = exp.get("protein_ms", [])
        if hpa_ms:
            df_ms = pd.DataFrame(hpa_ms)
            st.dataframe(df_ms, use_container_width=True, hide_index=True)
            st.bar_chart(df_ms.set_index("tissue")["ms_intensity"].head(20))
        else:
            st.info("HPA MS parquet not loaded — run setup/download_data.py first.")

    # ─ Tab 4: Cell Types ───────────────────────────────────────────────────────
    with tab_celltypes:
        ct = (full_dossier.get("expression") or {}).get("cell_type", [])
        if ct:
            df_ct = pd.DataFrame(ct)
            st.dataframe(df_ct, use_container_width=True, hide_index=True)
        else:
            st.info(
                "Cell type data not available. "
                "Install `cellxgene-census` (Phase 3) to enable this tab."
            )

    # ─ Tab 5: Evidence (raw JSON) ──────────────────────────────────────────────
    with tab_evidence:
        col_a, col_b = st.columns(2)
        with col_a:
            st.markdown("### Data source coverage")
            coverage = {
                "Open Targets diseases": len(full_dossier.get("diseases", [])),
                "Open Targets drugs":    len(full_dossier.get("drugs", [])),
                "Reactome pathways":     len(full_dossier.get("pathway", [])),
                "Drug mechanisms":       len(full_dossier.get("drug_mech", [])),
                "Perturbation edges":    len(full_dossier.get("perturbation", [])),
                "GTEx tissues":          len((full_dossier.get("expression") or {}).get("tissue", [])),
                "HPA IHC entries":       len((full_dossier.get("expression") or {}).get("protein", [])),
                "HPA MS tissues":        len((full_dossier.get("expression") or {}).get("protein_ms", [])),
            }
            st.dataframe(
                pd.DataFrame(coverage.items(), columns=["Source", "Rows"]),
                use_container_width=True,
                hide_index=True,
            )
        with col_b:
            st.markdown("### Full unabridged JSON")
            with st.expander("View raw dossier"):
                st.json(full_dossier)

elif not gene_query:
    st.info("Enter a gene symbol above and click **Generate Dossier**.")
