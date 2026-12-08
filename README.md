# Gene Target Intelligence Agent

A local Streamlit dashboard for fast therapeutic-target profiling. Enter a gene symbol or a common alias
(e.g. `EGFR`, `cMyc`, `AAT`) and it assembles a dossier covering:
- disease associations and the drug landscape;
- tissue and cell-type expression;
- pathways and LINCS knockdown signatures;
- **Gene → Pathway → Disease ← Drug** chains from a local knowledge graph.

A Groq-hosted LLM then writes a narrative that uses only the retrieved data.

All commands below run from this folder (`gene_agent/`).

---

## Quick start

```bash
# 1. Environment (first time)
conda env create -f environment.yml
conda activate gene_agent

# 2. Credentials
cp .env.example .env        # then set GROQ_API_KEY, GROQ_MODEL and DEMO_PASSWORD

# 3. Data: see "Building the data" (data/ is not in git, about 2 GB)

# 4. Run
streamlit run app.py --server.port 8501
```

To share the dashboard as a temporary public demo through a Cloudflare tunnel, run `./start_demo.sh`. It prints a
new `trycloudflare.com` URL each time. Stop it with `./stop_demo.sh`. It needs
[`cloudflared`](https://developers.cloudflare.com/cloudflare-one/connections/connect-networks/downloads/) and runs the
`python` of the active environment; set `PYTHON=/path/to/python` to use a different one.

### `.env` settings

| Variable | Purpose |
|---|---|
| `GROQ_API_KEY` | Server key for the AI narrative (free at [console.groq.com](https://console.groq.com)). A key pasted in the sidebar is used for that browser session only |
| `GROQ_MODEL` | Groq model ID. Default `openai/gpt-oss-120b`; `openai/gpt-oss-20b` is faster |
| `DEMO_PASSWORD` | Login password. Remove the line to turn off the login screen |

`.env` is git-ignored. Never commit keys.

---

## Building the data

```bash
bash setup/download_data.sh            # raw files → data/
python ingestion/build_graph.py        # base knowledge graph (Reactome, HPA, GTEx, DGIdb, OmniPath, seed genes)
python ingestion/build_ot_bulk.py      # genome-wide Open Targets layer (≈700 MB download, 10–15 min)
python setup/build_lincs_sigs.py       # LINCS knockdown signatures
python setup/precompute_scrna.py       # GTEx snRNA-seq cell-type means
python setup/validate_data.py          # sanity check
python tests/stress_kg.py              # exit code 0 = all checks pass
```

- `build_ot_bulk.py --dry-run` prints the edge counts and writes nothing. Each real run first backs up
  `edges.parquet` and `nodes.parquet` to `data/archive/*.bak-YYYYmmdd-HHMMSS`.
- To follow a new Open Targets release, change `OT_RELEASE` in `build_ot_bulk.py`.
- The graph is two Parquet files (`data/edges.parquet`, `data/nodes.parquet`). `graph/loader.py` builds DuckDB views
  over them in memory each time it connects, so the repo can be moved or cloned without breaking anything.

Current build (Open Targets 26.03): 2,048,166 edges and 64,985 nodes.

---

## Layout

```
gene_agent/
├── app.py                 Streamlit dashboard (entry point)
├── coordinator.py         Runs the evidence agents concurrently; trims the dossier for the LLM
├── llm.py                 Groq calls: executive summary + integrated analysis, with fallbacks
├── config.py              Paths, model, GTEx release (reads .env)
├── agents/                One module per evidence source
│   ├── harmonizer.py        alias → canonical symbol / IDs (MyGene.info)
│   ├── disease_drug.py      Open Targets diseases + drugs
│   ├── drug_mech.py         mechanism of action (ChEMBL, DGIdb)
│   ├── pathway.py           Reactome
│   ├── perturbation.py      LINCS L1000 signatures + Enrichr
│   └── expression.py        GTEx bulk + snRNA-seq, HPA IHC + mass spec
├── graph/
│   ├── loader.py            DuckDB connection, subgraph loading
│   ├── chains.py            chain extraction and scoring
│   ├── extend_kg.py         adds genes that are missing from the KG on demand
│   └── schema.py            node/edge types, clinical-stage weights, broad disease terms
├── components/network_viz.py  therapeutic network view
├── ingestion/             Knowledge-graph builders
├── setup/                 Download / precompute / validate scripts
├── tests/stress_kg.py     Regression checks for the KG and chains
├── archive/               Retired code (see archive/README.md)
└── data/                  Not in git; data/archive/ holds old builds
```

## Dashboard tabs

| Tab | Shows |
|---|---|
| Target Profile | Identity, key metrics, AI executive summary |
| Clinical Evidence | Disease association scores, drugs by clinical phase, mechanisms |
| Expression Atlas | GTEx bulk TPM, HPA protein (IHC + MS), snRNA-seq cell types |
| Biology | Reactome pathways, LINCS knockdown signature and enrichment |
| Mechanistic Insight | Pathway → disease → drug chains (Sankey, table, network), integrated AI analysis |
| How It Works | Pipeline diagram |

---

## How chains are scored

`graph/chains.py → extract_chains(gene, top_k=5)`:

1. **Candidates:**
   - top-K pathways (evidence, then *smallest pathway first*, so specific pathways beat hubs like "Signal
     Transduction");
   - top-K diseases (association score), skipping broad terms such as "cancer";
   - drugs acting directly on the gene (clinical stage, then evidence).
2. **Real edges only:** a chain is kept only if `pathway -[implicated_in]-> disease` and
   `drug -[indicated_for]-> disease` both exist. If the graph has no such edges, a cross-join fallback runs and its
   chains are tagged `inferred`.
3. **Score:** the sum of the logs of the link scores (gene→pathway, pathway→disease, drug→disease) plus the log of
   the drug's clinical-stage weight. Weights are in `graph/schema.PHASE_SCORE`: Approved 1.0, Phase 4 0.9,
   Phase 3 0.8, Phase 2 0.6, Phase 1 0.5, Preclinical 0.3. Zero is the best possible score; lower is weaker.
4. **One chain per (disease, drug):** each pair keeps its best pathway. The other pathways that reach the same
   disease are listed as "Also via".
5. **Diversity cap:** at most `max(2, K // 3)` drugs per disease. Ties go to the drug that more independent
   databases (Open Targets, DGIdb) link to the gene, then to the name. Every ranking has explicit tie-breaks, so the
   output is identical between runs.

---

## Data sources

| Source | Provides |
|---|---|
| [Open Targets](https://platform.opentargets.org) 26.03 | Disease associations, drug mechanisms, clinical indications |
| [DGIdb](https://www.dgidb.org) | Drug–gene interactions |
| [Reactome](https://reactome.org) | Pathway membership |
| [GTEx](https://gtexportal.org) v11 (2025-08-22) | Bulk median TPM, 68 tissues / sub-compartments; snRNA-seq atlases |
| [Human Protein Atlas](https://www.proteinatlas.org) | Protein IHC and mass spec |
| [LINCS L1000](https://lincsproject.org) via SigCom | CRISPR / shRNA knockdown signatures |
| [Enrichr](https://maayanlab.cloud/Enrichr) | Enrichment of LINCS up/down genes |
| [OmniPath](https://omnipathdb.org) | Causal gene–gene signalling edges |
| [MyGene.info](https://mygene.info) | Alias and ID resolution |
| [Groq](https://groq.com) | LLM inference |

---

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| AI panel says *"Groq model '…' is not available"* | Groq retired the model. Pick a current one from [console.groq.com/docs/models](https://console.groq.com/docs/models), set `GROQ_MODEL` in `.env` and restart |
| AI panel says *"Invalid API key"* | Replace `GROQ_API_KEY` in `.env`, or paste a key in the sidebar (⚙️ Settings & Status) |
| *"KG not built"* in the sidebar | `data/edges.parquet` is missing; run the build steps above |
| Results differ from a colleague's | Check that you both built `data/` from the same Open Targets release |

## Known limitations

- `app.py` still uses `use_container_width` and `st.components.v1.html`. Newer Streamlit versions remove both, so
  pin Streamlit at 1.58 or migrate them before upgrading.
- About 1,728 DGIdb edges in the current `edges.parquet` point at the placeholder gene `"NULL"`. The builders now
  drop them, so the next rebuild removes them. They don't affect any real gene.
