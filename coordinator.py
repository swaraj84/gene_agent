"""
Coordinator — harmonizes IDs, runs five tool agents concurrently,
merges results into the canonical target dossier JSON, and
produces a token-optimised string for the LLM synthesis layer.
"""
import concurrent.futures
import json

from agents import harmonizer, disease_drug, pathway, drug_mech, perturbation, expression
import config


# ── Dossier assembly ───────────────────────────────────────────────────────────

def assemble_target_dossier(gene_input: str) -> dict:
    """
    Main entry point.  Returns full target dossier dict:
      {gene, ensembl_id, entrez_id, diseases, drugs, drug_mech,
       pathways, perturbation, expression}
    Any agent failure is logged but does not crash the pipeline.
    """
    # Step 1: ID harmonization — must complete before concurrent agents
    harmonized = harmonizer.run(gene_input)
    ensembl_id = harmonized.get("ensembl_id", "")
    entrez_id  = harmonized.get("entrez_id",  "")
    symbol     = harmonized.get("symbol", gene_input)

    dossier: dict = {
        "gene":         symbol,
        "ensembl_id":   ensembl_id,
        "entrez_id":    entrez_id,
        "resolved_from": harmonized.get("resolved_from", ""),
    }

    if not ensembl_id:
        print(f"[coordinator] WARNING: could not resolve Ensembl ID for '{gene_input}'")

    # Step 2: concurrent tool execution
    with concurrent.futures.ThreadPoolExecutor() as executor:
        futures = {
            executor.submit(disease_drug.fetch, ensembl_id):                    "disease_drug",
            executor.submit(pathway.fetch, entrez_id):                          "pathway",
            executor.submit(drug_mech.fetch, symbol):                           "drug_mech",
            executor.submit(perturbation.fetch, symbol, entrez_id):             "perturbation",
            executor.submit(expression.fetch, ensembl_id, symbol):              "expression",
        }

        for future in concurrent.futures.as_completed(futures):
            key = futures[future]
            try:
                result = future.result()
                if key == "disease_drug":
                    dossier["diseases"] = result.get("diseases", [])
                    dossier["drugs"]    = result.get("drugs",    [])
                else:
                    dossier[key] = result
            except Exception as e:
                print(f"[coordinator] Agent '{key}' failed: {e}")
                dossier[key] = []  # safe empty default

    return dossier


# ── Token optimisation ─────────────────────────────────────────────────────────

def optimize_tokens_for_llm(dossier: dict) -> str:
    """
    Strips empty fields and truncates large arrays before sending to the LLM.
    Returns minified JSON (no whitespace) to minimise token consumption.
    The UI always receives the full untruncated dossier.
    """
    exp = dossier.get("expression", {})

    # Summarise expression instead of sending raw tissue rows
    tissue_rows = exp.get("tissue", [])
    top_tissues = [t["tissue"] for t in tissue_rows[:5]]
    expr_summary = f"High expression in: {', '.join(top_tissues)}" if top_tissues else "Not available"

    optimized = {
        "gene":        dossier.get("gene"),
        "diseases":    dossier.get("diseases", [])[:config.MAX_DISEASES],
        "drugs":       dossier.get("drugs",    [])[:config.MAX_DRUGS],
        "pathways":    [
            {"name": p.get("pathway_name", p.get("pathway", ""))}
            for p in (dossier.get("pathway") or dossier.get("pathways") or [])
            [:config.MAX_PATHWAYS]
        ],
        "perturbation": [
            {k: v for k, v in p.items() if k in ("tier", "effect", "pathway", "drug", "target")}
            for p in (dossier.get("perturbation", []))[:config.MAX_PERTURBATIONS]
        ],
        "expression_summary": expr_summary,
    }

    # Drop completely empty values to avoid wasting tokens on [] or {}
    optimized = {k: v for k, v in optimized.items() if v not in (None, [], {}, "")}

    return json.dumps(optimized, separators=(",", ":"))
