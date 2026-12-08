"""
LLM synthesis layer — converts the token-optimised dossier JSON into a
3-paragraph executive narrative using Groq.

Fallback: structured plain-text summary when no key is set or API fails.
"""
import json
import re
import requests
from coordinator import optimize_tokens_for_llm
import config

_SYSTEM_INSTRUCTION = (
    "You are a bio-intelligence analyst.\n"
    "Review the provided minified JSON target dossier.\n"
    "Write a concise 3-paragraph executive summary covering:\n"
    "1. Top diseases associated with this gene and their evidence strength.\n"
    "2. Most advanced drugs targeting it and their mechanism of action.\n"
    "3. Key pathway memberships and perturbation effects.\n"
    "CRITICAL: Report ONLY data present in the provided JSON. "
    "If diseases, drugs, or pathways are missing or empty, explicitly state that. "
    "Do NOT invent specific drug names, disease names, mechanisms, or pathway names. "
    "Do not mention JSON, data structures, or technical formatting. "
    "Write for a translational scientist audience. "
    "Do NOT use markdown formatting — no ## headers, no ** bold markers, no * bullet points. "
    "Plain prose only."
)


_SECTION_LABELS = {
    "BIOLOGICAL CONTEXT", "DISEASE LANDSCAPE", "DRUG LANDSCAPE",
    "MECHANISTIC CONNECTIONS", "THERAPEUTIC OPPORTUNITY",
}

def _format_narrative(text: str) -> str:
    """
    Convert LLM plain-text output to HTML suitable for the narrative-box div.
    Handles:
      - ALL-CAPS section labels (from the new prompt)
      - Residual ## markdown headers (defensive fallback)
      - Residual **bold** and *italic* markers
      - Paragraph spacing
    """
    lines = text.splitlines()
    html_parts: list[str] = []
    para_buf: list[str] = []

    def flush_para():
        chunk = " ".join(para_buf).strip()
        if chunk:
            html_parts.append(f"<p>{chunk}</p>")
        para_buf.clear()

    for raw in lines:
        line = raw.strip()

        # All-caps section label (new prompt style)
        if line.upper() in _SECTION_LABELS:
            flush_para()
            title = line.title()
            html_parts.append(
                f'<p style="margin:1rem 0 0.2rem;font-size:0.82rem;font-weight:700;'
                f'letter-spacing:0.07em;text-transform:uppercase;color:#93C5FD">'
                f'{title}</p>'
            )
            continue

        # Residual ## markdown header (defensive)
        if line.startswith("## "):
            flush_para()
            title = line[3:].strip()
            html_parts.append(
                f'<p style="margin:1rem 0 0.2rem;font-size:0.82rem;font-weight:700;'
                f'letter-spacing:0.07em;text-transform:uppercase;color:#93C5FD">'
                f'{title}</p>'
            )
            continue

        if not line:
            flush_para()
        else:
            para_buf.append(line)

    flush_para()

    result = "\n".join(html_parts)
    # Strip residual ** and * markers
    result = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', result)
    result = re.sub(r'\*(.+?)\*',     r'<em>\1</em>',         result)
    return result


def _clean_error(e: Exception) -> str:
    msg = str(e)
    # requests' HTTPError text is only "404 Client Error: Not Found for url: …";
    # the useful reason is in Groq's JSON body, so read it when present.
    body = {}
    resp = getattr(e, "response", None)
    if resp is not None:
        try:
            body = resp.json().get("error", {}) or {}
        except ValueError:
            pass
    if body.get("code") == "model_not_found":
        return (f"Groq model '{config.GROQ_MODEL}' is not available (retired or no access). "
                "Set GROQ_MODEL in .env to a current model from console.groq.com/docs/models.")
    if body.get("message"):
        msg = f"{msg.split(' for url')[0]}: {body['message']}"
    if "429" in msg or "rate_limit" in msg.lower() or "quota" in msg.lower():
        delay = re.search(r"retry after (\d+)", msg, re.IGNORECASE)
        return f"Rate limit — retry in {delay.group(1)}s." if delay else "Rate limit reached."
    if "401" in msg or "invalid" in msg.lower() and "key" in msg.lower():
        return "Invalid API key."
    return msg[:120] + ("…" if len(msg) > 120 else "")


def _dossier_has_data(dossier: dict) -> bool:
    """True if the dossier contains at least one disease, drug, or pathway."""
    return bool(
        dossier.get("diseases") or dossier.get("drugs") or dossier.get("pathway")
    )


def generate_narrative(full_dossier: dict, api_key: str | None = None) -> str:
    """
    Calls Groq and returns a narrative string. Never raises.

    api_key: per-session key (e.g. from the sidebar); falls back to the server
    key in config. Passed explicitly so concurrent sessions never share a key.
    """
    key = api_key or config.GROQ_API_KEY
    if not key:
        return _fallback_summary(full_dossier, no_key=True)
    if not _dossier_has_data(full_dossier):
        gene = full_dossier.get("gene", "this gene")
        return (
            f"No disease, drug, or pathway data was retrieved for **{gene}**.  \n"
            "This may mean the gene symbol was not recognised by Open Targets or Reactome.  \n"
            "Try the canonical HGNC symbol (e.g. POU5F1 instead of OCT4A)."
        )

    prompt = f"Target data: {optimize_tokens_for_llm(full_dossier)}"
    try:
        resp = requests.post(
            "https://api.groq.com/openai/v1/chat/completions",
            headers={
                "Authorization": f"Bearer {key}",
                "Content-Type": "application/json",
            },
            json={
                "model": config.GROQ_MODEL,
                "messages": [
                    {"role": "system", "content": _SYSTEM_INSTRUCTION},
                    {"role": "user",   "content": prompt},
                ],
                "temperature": 0.3,
                "max_tokens": 1024,
            },
            timeout=30,
        )
        resp.raise_for_status()
        text = resp.json()["choices"][0]["message"]["content"]
        if text:
            return _format_narrative(text)
    except Exception as e:
        print(f"[llm] Groq failed: {e}")
        return _fallback_summary(full_dossier, api_error=_clean_error(e))

    return _fallback_summary(full_dossier)


_HOLISTIC_SYSTEM = """You are a senior drug discovery scientist synthesising multi-layer genomic and clinical data on a therapeutic target.

CRITICAL GROUNDING RULE: Report ONLY what is explicitly present in the provided JSON data. Do NOT invent drug names, disease names, pathway names, gene names, or mechanisms not present in the input. If a data layer is empty or sparse, explicitly acknowledge that rather than filling in from prior knowledge. This data comes from public databases and must be accurately reported.

Write a holistic 5-section analysis that explicitly draws connections across the data layers provided. Reference specific gene names, pathway names, disease names, and drug names throughout. Do not use bullet points — write in dense scientific prose. Audience: translational scientists and drug discovery directors.

Do NOT use markdown formatting — no ## headers, no ** bold markers, no * bullet points.
Use exactly these plain-text section labels on their own line, followed immediately by the prose:

BIOLOGICAL CONTEXT
How the gene functions, its key pathway roles, expression patterns, and causal signaling relationships with other genes.

DISEASE LANDSCAPE
Which diseases show the strongest evidence, the quality of that evidence, and the relative clinical priority.

DRUG LANDSCAPE
The full clinical spectrum from approved to preclinical. Name specific drugs, their mechanisms, and which diseases each addresses.

MECHANISTIC CONNECTIONS
Explicitly trace gene → pathway → disease → drug chains. Explain how the gene's pathway membership translates into the observed disease associations and how existing drugs intervene at those pathway nodes.

THERAPEUTIC OPPORTUNITY
Where the unmet need lies — diseases with strong evidence but no approved drug, approved drugs being repurposed, perturbation phenotypes that suggest novel intervention points, and key open questions for the field.

Write 3-5 sentences per section. Be specific. No hedging unless data is genuinely absent."""


def generate_holistic_narrative(
    gene: str,
    dossier: dict,
    chains: list,
    kg_stats: dict,
    perturbation: list,
    api_key: str | None = None,
) -> str:
    """
    Sends all available data layers to Groq and returns a comprehensive
    5-section integrated analysis. Never raises.

    api_key: per-session key; falls back to the server key in config.
    """
    key = api_key or config.GROQ_API_KEY
    if not key:
        return _holistic_fallback(gene, dossier, no_key=True)
    if not _dossier_has_data(dossier) and not chains:
        return (
            f"No data found for **{gene}** in the connected databases.  \n"
            "The gene may not be in Open Targets, Reactome, or DGIdb.  \n"
            "Try the canonical HGNC symbol."
        )

    # Build LINCS context
    t3 = next((r for r in perturbation if r.get("tier") == 3), {})
    lincs_up   = t3.get("top_up",   [])[:10]
    lincs_down = t3.get("top_down", [])[:10]

    # OmniPath causal context
    t2_edges = [
        {"from": r.get("source", ""), "to": r.get("target", ""), "effect": r.get("effect", "")}
        for r in perturbation if r.get("tier") == 2
    ][:10]

    condensed = {
        "gene": gene,
        "diseases": [
            {"name": d.get("name", ""), "score": round(float(d.get("score", 0)), 3)}
            for d in dossier.get("diseases", [])[:10]
        ],
        "drugs": [
            {"name": d.get("name", ""), "phase": d.get("phase", ""), "moa": d.get("moa", "")}
            for d in dossier.get("drugs", [])[:10]
        ],
        "pathways": [
            p.get("pathway_name", p.get("pathway", ""))
            for p in dossier.get("pathway", [])[:8]
        ],
        "top_kg_pathways": [
            p.get("pathway_name", "") for p in kg_stats.get("top_pathways", [])[:5]
        ],
        "mechanistic_chains": [
            {
                "pathway": c.get("pathway", ""),
                "disease": c.get("disease", ""),
                "drug":    c.get("drug",    ""),
                "phase":   c.get("phase",   ""),
            }
            for c in chains[:6]
        ],
        "knockdown_upregulated":   lincs_up,
        "knockdown_downregulated": lincs_down,
        "causal_signaling":        t2_edges,
        "expression_tissues": [
            {"tissue": t.get("tissue", ""), "level": t.get("protein_level", "")}
            for t in (dossier.get("expression", {}).get("protein", []) or [])[:5]
        ],
    }
    prompt = "Target data:\n" + json.dumps(condensed, separators=(",", ":"))

    try:
        resp = requests.post(
            "https://api.groq.com/openai/v1/chat/completions",
            headers={
                "Authorization": f"Bearer {key}",
                "Content-Type":  "application/json",
            },
            json={
                "model": config.GROQ_MODEL,
                "messages": [
                    {"role": "system", "content": _HOLISTIC_SYSTEM},
                    {"role": "user",   "content": prompt},
                ],
                "temperature": 0.25,
                "max_tokens":  1800,
            },
            timeout=45,
        )
        resp.raise_for_status()
        text = resp.json()["choices"][0]["message"]["content"]
        if text:
            return _format_narrative(text)
    except Exception as e:
        print(f"[llm] Holistic Groq failed: {e}")
        return _holistic_fallback(gene, dossier, api_error=_clean_error(e))

    return _holistic_fallback(gene, dossier)


def _holistic_fallback(gene: str, dossier: dict, no_key: bool = False, api_error: str = "") -> str:
    diseases = dossier.get("diseases", [])[:3]
    drugs    = dossier.get("drugs",    [])[:3]
    pathways = dossier.get("pathway",  [])[:3]
    d_str = ", ".join(d["name"] for d in diseases) or "no associations found"
    r_str = ", ".join(f"{d['name']} ({d.get('phase','?')})" for d in drugs) or "none listed"
    p_str = ", ".join(p.get("pathway_name", p.get("pathway", "")) for p in pathways) or "not available"
    if no_key:
        footer = "_Add a Groq API key in the sidebar to enable the holistic AI analysis._"
    elif api_error:
        footer = f"_{api_error}_"
    else:
        footer = "_AI narrative unavailable._"
    return (
        f"**{gene} — Disease associations**: {d_str}.\n\n"
        f"**Drugs**: {r_str}.\n\n"
        f"**Pathway context**: {p_str}.\n\n"
        f"{footer}"
    )


def _fallback_summary(dossier: dict, no_key: bool = False, api_error: str = "") -> str:
    gene     = dossier.get("gene", "Unknown")
    diseases = dossier.get("diseases", [])[:3]
    drugs    = dossier.get("drugs",    [])[:3]
    pathways = (dossier.get("pathway") or dossier.get("pathways") or [])[:3]

    d_str = ", ".join(d["name"] for d in diseases) if diseases else "no associations found"
    r_str = ", ".join(f"{d['name']} ({d.get('phase', '?')})" for d in drugs) if drugs else "none listed"
    p_str = ", ".join(p.get("pathway_name", p.get("pathway", "")) for p in pathways) if pathways else "not available"

    if no_key:
        footer = "Add a Groq API key in the sidebar to enable AI narrative."
    elif api_error:
        footer = api_error
    else:
        footer = "AI narrative unavailable."

    return (
        f"**{gene} — Disease associations**: {d_str}.\n\n"
        f"**Drugs**: {r_str}.\n\n"
        f"**Pathway context**: {p_str}.\n\n"
        f"_{footer}_"
    )
