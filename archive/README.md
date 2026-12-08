# Archive

Code no longer used by `app.py`. Kept for reference only. Do not run these files: their
dependencies and data paths may no longer match.

| File | Why archived |
|------|--------------|
| `dashboard.py` | Single-tab prototype from before the knowledge graph; replaced by `app.py` |
| `kg_dashboard.py` | Standalone KG tab prototype; replaced by `app.py` (imports `graph.summarize`, now archived) |
| `summarize.py` | Was `graph/summarize.py`, the KG-level LLM narrative. Only `kg_dashboard.py` used it; `app.py` uses `llm.py` |

## Data backups (not in git)

`data/` is git-ignored. `ingestion/build_ot_bulk.py` backs up `edges.parquet` and `nodes.parquet`
to `data/archive/*.bak-YYYYmmdd-HHMMSS` before each rebuild.
