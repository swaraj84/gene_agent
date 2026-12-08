"""
LLM summarization for the knowledge graph — 3-sentence mechanistic narrative.
Uses Groq. Falls back to structured plain-text if unavailable.
"""
import json, os, re, sys
import requests

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import config

_SYSTEM_INSTRUCTION = (
    "You are a drug discovery intelligence analyst.\n"
    "Write exactly 3 sentences for a target profile:\n"
    "1. Biological role and key pathway context.\n"
    "2. Disease associations and clinical relevance.\n"
    "3. Drug landscape: most advanced drug, its mechanism, and clinical stage.\n"
    "CRITICAL: Report ONLY what is present in the provided data. "
    "Do NOT invent drug names, disease names, pathway names, or mechanisms. "
    "If a field is empty or absent, say so rather than filling in from memory. "
    "Be specific — state gene names, pathway names, drug names. No superlatives. "
    "No hedging unless data is absent. Audience: translational scientists."
)


def _clean_error(e: Exception) -> str:
    msg = str(e)
    if "429" in msg or "rate_limit" in msg.lower() or "quota" in msg.lower():
        delay = re.search(r"retry after (\d+)", msg, re.IGNORECASE)
        return f"Rate limit — retry in {delay.group(1)}s." if delay else "Rate limit reached."
    if "401" in msg or "invalid" in msg.lower() and "key" in msg.lower():
        return "Invalid API key."
    return msg[:120] + ("…" if len(msg) > 120 else "")


def generate_narrative(gene_name: str, chains: list[dict], top_stats: dict,
                       api_key: str | None = None) -> str:
    """
    Condenses chains + top_stats → Groq → 3-sentence summary.
    Never raises; returns a structured fallback on any error.

    api_key: per-session key; falls back to the server key in config.
    """
    key = api_key or config.GROQ_API_KEY
    if not key:
        return _fallback(gene_name, top_stats, no_key=True)

    condensed = {
        "gene":         gene_name,
        "top_pathways": [p["pathway_name"] for p in top_stats.get("top_pathways", [])[:3]],
        "top_diseases": [d["disease_name"] for d in top_stats.get("top_diseases", [])[:3]],
        "top_drugs":    [
            f"{d['drug_name']} ({d.get('moa', '?')} / {d.get('phase', '?')})"
            for d in top_stats.get("top_drugs", [])[:3]
        ],
        "top_chains": [
            f"{c['gene']} → {c['pathway']} → {c['disease']} → {c['drug']}"
            for c in chains[:3]
        ],
    }
    prompt = "Target data: " + json.dumps(condensed, separators=(",", ":"))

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
                "temperature": 0.2,
                "max_tokens": 512,
            },
            timeout=30,
        )
        resp.raise_for_status()
        text = resp.json()["choices"][0]["message"]["content"]
        if text:
            return text
    except Exception as e:
        print(f"[summarize] Groq failed: {e}")
        return _fallback(gene_name, top_stats, api_error=_clean_error(e))

    return _fallback(gene_name, top_stats)


def _fallback(gene: str, stats: dict, no_key: bool = False, api_error: str = "") -> str:
    pw  = ", ".join(p["pathway_name"] for p in stats.get("top_pathways", [])[:2]) or "unknown pathways"
    dis = ", ".join(d["disease_name"] for d in stats.get("top_diseases", [])[:2]) or "no associations"
    dr  = stats.get("top_drugs", [{}])[0] if stats.get("top_drugs") else {}
    drug_str = f"{dr.get('drug_name', 'no drug')} ({dr.get('phase', '?')})" if dr else "no drugs found"

    if no_key:
        footer = "Add a Groq API key in the sidebar to enable AI narrative."
    elif api_error:
        footer = api_error
    else:
        footer = "AI narrative unavailable."

    return (
        f"{gene} participates in {pw}. "
        f"It is associated with {dis}. "
        f"The most advanced therapeutic is {drug_str}.\n\n"
        f"_{footer}_"
    )
