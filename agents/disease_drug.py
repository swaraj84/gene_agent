"""Disease and drug associations via Open Targets GraphQL API (free, no key)."""
import requests

OPENTARGETS_URL = "https://api.platform.opentargets.org/api/v4/graphql"

# Field names as of Open Targets Platform API v4 (2025):
#   knownDrugs → drugAndClinicalCandidates
#   maximumClinicalTrialPhase → maximumClinicalStage  (enum: PHASE_1..APPROVED)
#   phase (row-level) → maxClinicalStage
#   disease { name } → diseases { disease { name } }
_QUERY = """
query TargetInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    approvedSymbol
    associatedDiseases(page: {index: 0, size: 50}) {
      rows {
        disease { id name }
        score
      }
    }
    drugAndClinicalCandidates {
      rows {
        maxClinicalStage
        drug {
          name
          maximumClinicalStage
          mechanismsOfAction { rows { mechanismOfAction } }
        }
        diseases { disease { name } }
      }
    }
  }
}
"""

# Map Open Targets phase enum to numeric for sorting
_PHASE_ORDER = {
    "APPROVED": 5, "PHASE_4": 4, "PHASE_3": 3,
    "PHASE_2": 2, "PHASE_1": 1, "PRECLINICAL": 0,
}


def fetch(ensembl_id: str) -> dict:
    """
    Returns:
      {
        "diseases": [{"name", "id", "score"}, ...],
        "drugs":    [{"name", "phase", "moa", "disease"}, ...]
      }
    """
    resp = requests.post(
        OPENTARGETS_URL,
        json={"query": _QUERY, "variables": {"ensemblId": ensembl_id}},
        timeout=20,
    )
    resp.raise_for_status()
    target = resp.json().get("data", {}).get("target") or {}

    diseases = []
    for row in target.get("associatedDiseases", {}).get("rows", []):
        diseases.append({
            "name":  row["disease"]["name"],
            "id":    row["disease"]["id"],
            "score": round(row.get("score", 0), 4),
        })
    diseases.sort(key=lambda d: -d["score"])

    seen_drugs: set = set()
    drugs = []
    for row in target.get("drugAndClinicalCandidates", {}).get("rows", []):
        drug = row["drug"]
        name = drug["name"]
        if name in seen_drugs:
            continue
        seen_drugs.add(name)
        moa_rows = drug.get("mechanismsOfAction", {}).get("rows", [])
        moa = moa_rows[0]["mechanismOfAction"] if moa_rows else ""
        phase_str = row.get("maxClinicalStage") or drug.get("maximumClinicalStage", "")
        # Pull first non-null disease name from the diseases list
        disease_name = ""
        for d_entry in row.get("diseases", []):
            d = d_entry.get("disease")
            if d and d.get("name"):
                disease_name = d["name"]
                break
        drugs.append({
            "name":    name,
            "phase":   phase_str,
            "moa":     moa,
            "disease": disease_name,
        })
    drugs.sort(key=lambda d: -_PHASE_ORDER.get(d["phase"], -1))

    return {"diseases": diseases, "drugs": drugs}
