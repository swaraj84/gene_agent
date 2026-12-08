"""ID harmonization via MyGene.info — resolves symbols/Entrez/Ensembl to canonical IDs."""
import re
import requests

# Batch symbol → canonical IDs uses the /query endpoint, not /gene
MYGENE_URL = "https://mygene.info/v3/query"


def _query_mygene(queries: list) -> list:
    resp = requests.post(
        MYGENE_URL,
        json={
            "q":       queries,
            "scopes":  "symbol,alias,ensembl.gene,entrezgene",
            "fields":  "symbol,ensembl.gene,entrezgene,uniprot",
            "species": "human",
        },
        timeout=15,
    )
    resp.raise_for_status()
    return [_parse_hit(h) for h in resp.json()]


def _isoform_fallback(query: str) -> str:
    """
    Strips a trailing single letter after a digit (OCT4A → OCT4).
    Returns empty string if no stripping applies.
    """
    m = re.match(r'^([A-Z0-9]{2,}\d)[A-Z]$', query.upper())
    return m.group(1) if m else ""


def _c_prefix_fallback(query: str) -> str:
    """
    Handles oncology c-prefix notation: cMyc → MYC, cKit → KIT, cMet → MET.
    Matches a lowercase 'c' followed immediately by an uppercase letter.
    Returns empty string if pattern doesn't match.
    """
    m = re.match(r'^c([A-Z][A-Za-z0-9]+)$', query)
    return m.group(1).upper() if m else ""


_SUGGEST_NOISE = re.compile(
    r'^(LOC|TRI-|LINC|MIR|SNOR|TTTY|FAM\d)|(-AS\d|-OT\d|-IT\d)', re.IGNORECASE
)


def suggest(prefix: str, size: int = 6) -> list[str]:
    """
    Returns up to `size` protein-coding gene symbols whose symbol starts with prefix.
    Filters noise (pseudogenes, ncRNA, antisense), sorts shorter/exact matches first.
    """
    if not prefix or len(prefix) < 2:
        return []
    try:
        resp = requests.get(
            MYGENE_URL,
            params={
                "q":       f"symbol:{prefix.upper()}*",
                "fields":  "symbol,type_of_gene",
                "species": "human",
                "size":    size * 4,   # fetch extra; filter reduces the set
            },
            timeout=5,
        )
        resp.raise_for_status()
        hits = resp.json().get("hits", [])

        seen, candidates = set(), []
        for h in hits:
            s = h.get("symbol", "")
            if (s and s not in seen
                    and h.get("type_of_gene") == "protein-coding"
                    and not _SUGGEST_NOISE.search(s)):
                seen.add(s)
                candidates.append(s)

        # Sort: exact prefix match first, then by symbol length, then alpha
        up = prefix.upper()
        candidates.sort(key=lambda s: (not s.upper().startswith(up), len(s), s))
        return candidates[:size]
    except Exception:
        return []


def run(gene_input: str | list) -> dict | list:
    """
    Accepts a gene symbol, Entrez ID, or Ensembl ID (or a list of them).
    Returns a dict (single query) or list of dicts (batch) with keys:
      query, ensembl_id, entrez_id, uniprot_id, symbol

    For single queries that fail to resolve, falls back to:
      1. Uppercase form of the query
      2. Isoform suffix stripped (e.g. OCT4A → OCT4)
    """
    single = isinstance(gene_input, str)
    queries = [gene_input] if single else list(gene_input)

    parsed = _query_mygene(queries)

    # Single-query fallback chain when nothing resolved
    if single and not parsed[0]["ensembl_id"]:
        original = queries[0]
        candidates = []
        upper = original.upper()
        if upper != original:
            candidates.append(upper)
        stripped = _isoform_fallback(original)
        if stripped and stripped not in candidates:
            candidates.append(stripped)
        c_stripped = _c_prefix_fallback(original)
        if c_stripped and c_stripped not in candidates:
            candidates.append(c_stripped)

        for candidate in candidates:
            fb = _query_mygene([candidate])
            if fb[0]["ensembl_id"]:
                fb[0]["query"] = original          # preserve what the user typed
                fb[0]["resolved_from"] = candidate # note the alias used
                return fb[0]

    return parsed[0] if single else parsed


def _parse_hit(hit: dict) -> dict:
    ensembl = hit.get("ensembl", {})
    if isinstance(ensembl, list):      # multiple Ensembl entries → take first
        ensembl = ensembl[0]
    ensembl_id = ensembl.get("gene", "") if isinstance(ensembl, dict) else ""

    uniprot = hit.get("uniprot", {})
    sp = uniprot.get("Swiss-Prot", "") if isinstance(uniprot, dict) else ""
    uniprot_id = sp if isinstance(sp, str) else (sp[0] if sp else "")

    return {
        "query":      hit.get("query", ""),
        "symbol":     hit.get("symbol", hit.get("query", "")),
        "ensembl_id": ensembl_id,
        "entrez_id":  str(hit.get("entrezgene", "")),
        "uniprot_id": uniprot_id,
    }
