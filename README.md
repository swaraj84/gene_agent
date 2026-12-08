# Gene Target Intelligence Agent

A Streamlit dashboard for fast therapeutic-target profiling. Type a gene symbol or a common alias (e.g. `EGFR`,
`cMyc`, `AAT`) and it builds a target dossier from public data:

- disease associations and the drug landscape (Open Targets, DGIdb, ChEMBL);
- tissue and cell-type expression (GTEx, Human Protein Atlas);
- pathways and LINCS knockdown signatures (Reactome, LINCS L1000, Enrichr);
- **Gene → Pathway → Disease ← Drug** chains from a local knowledge graph.

An optional LLM (via the Groq API) then writes a plain-English summary that is grounded in the retrieved data only.

![Target Profile tab for ERBB2: key metrics and the AI target narrative](assets/target_profile.png)

> Research prototype. Outputs summarise public databases and are not clinical advice.

---

## Quick start

Run all commands from the folder that contains `app.py`.

```bash
# 1. Get the code and create the environment (first time only)
git clone https://github.com/swaraj84/gene_agent.git
cd gene_agent
conda env create -f environment.yml
conda activate gene_agent

# 2. Settings: copy the template, then edit .env (see "AI narrative: Groq API key" below)
cp .env.example .env

# 3. Data: build data/ once (about 2 GB, not in git). See "Building the data"

# 4. Run, then open http://localhost:8501
streamlit run app.py --server.port 8501
```

The dashboard also calls public web APIs (Open Targets, MyGene.info, LINCS, Enrichr), so it needs internet access.

---

## AI narrative: Groq API key

The AI text is optional. **Without a key everything else works**: charts, tables and chains are unchanged, and the
AI panels show a short rule-based summary with the note *"Add a Groq API key in the sidebar to enable AI
narrative."*

**1. Get a key (free).** Sign in at [console.groq.com](https://console.groq.com), open **API Keys**, click
**Create API Key** and copy it straight away (it starts with `gsk_`).

**2. Give it to the dashboard.** Use one of these two options:

| Option | How | Who it serves |
|---|---|---|
| **A. `.env` file** (recommended) | Put `GROQ_API_KEY=gsk_...` in `.env` and restart Streamlit | Every visitor to this dashboard. The key stays on the server |
| **B. Sidebar** | Open **⚙️ Settings & Status** in the sidebar and paste the key into the password box | Your browser session only. Not written to disk; gone when the tab closes |

A key in the sidebar overrides the `.env` key for that session. When a key is active, the sidebar shows **"AI
synthesis active"**. With a `.env` key, the sidebar box reads "Using server key" and never shows the key.

**3. Where AI text appears.**
- **Target Profile** tab: executive summary.
- **Mechanistic Insight** tab: integrated analysis of the chains, network and knockdown data.

**What is sent to Groq.** Only a trimmed summary of the public data shown on screen: the top 5 diseases,
5 drugs, 10 pathways and 5 perturbation signatures (limits in `config.py`). Nothing else leaves your machine.

**Model.** `GROQ_MODEL` in `.env` picks the model. The default is `openai/gpt-oss-120b`; `openai/gpt-oss-20b` is
faster. Groq retires models from time to time. If the AI panel says *"Groq model '…' is not available"*, choose a
current model from [console.groq.com/docs/models](https://console.groq.com/docs/models).

**Keep the key private.** `.env` is git-ignored, so `git add` never picks it up. Don't paste the key into code,
issues or screenshots. If a key leaks, delete it in the Groq console and create a new one.

### All `.env` settings

| Variable | Required | Purpose |
|---|---|---|
| `GROQ_API_KEY` | No | Groq key for the AI narrative (see above) |
| `GROQ_MODEL` | No | Groq model ID. Default `openai/gpt-oss-120b` |
| `DEMO_PASSWORD` | No | Turns on a login screen. Off by default (see "Login password") |

---

## Login password

There is **no built-in password**. You choose it, and by default it's off, so the dashboard opens straight away on
your own machine.

To turn the login screen on, which you should do before sharing the app publicly:

1. In `.env`, add or uncomment a line with a password of your choice, e.g. `DEMO_PASSWORD=choose_a_password`.
2. Restart Streamlit (or `./stop_demo.sh` then `./start_demo.sh`).
3. Give the password to your visitors. Each browser session asks for it once.

To change it, edit the line and restart. To turn it off again, delete or comment out the line.

The password lives only in your `.env`, which git ignores. It is a simple gate for demos, not user accounts.

---

## Sharing a temporary demo

`./start_demo.sh` starts the dashboard and opens a Cloudflare quick tunnel. It prints a public
`https://….trycloudflare.com` URL, which is new on each start. `./stop_demo.sh` stops both.

- Requires [`cloudflared`](https://developers.cloudflare.com/cloudflare-one/connections/connect-networks/downloads/).
- Uses the `python` of the active environment. To use another one: `PYTHON=/path/to/python ./start_demo.sh`.
- Anyone with the URL can reach the app, and their AI requests use your `.env` Groq key. **Set `DEMO_PASSWORD`
  first** (see "Login password"). The script warns you if it isn't set.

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
├── assets/                README screenshots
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

**Mechanistic Insight** for ERBB2: pathway → disease → drug chains as a Sankey diagram and a therapeutic network.

![Mechanistic Insight tab for ERBB2: pathway → disease → drug Sankey and therapeutic network](assets/mechanistic_insight.png)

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
| AI panel says *"Invalid API key"* | The key was mistyped or deleted. Create a new one at console.groq.com, put it in `.env` and restart, or paste it in the sidebar (⚙️ Settings & Status) |
| AI panel says *"Rate limit reached"* | Free-tier limit hit. Wait the time shown and try again |
| Sidebar says *"Add a Groq API key…"* | No key found. Check that `.env` sits next to `app.py`, the line reads `GROQ_API_KEY=gsk_...`, and Streamlit was restarted |
| *"KG not built"* in the sidebar | `data/edges.parquet` is missing; run the build steps above |
| Results differ from a colleague's | Check that you both built `data/` from the same Open Targets release |

## Known limitations

- `app.py` still uses `use_container_width` and `st.components.v1.html`. Newer Streamlit versions remove both, so
  pin Streamlit at 1.58 or migrate them before upgrading.
- About 1,728 DGIdb edges in the current `edges.parquet` point at the placeholder gene `"NULL"`. The builders now
  drop them, so the next rebuild removes them. They don't affect any real gene.

## Licence

MIT. See [LICENSE](LICENSE). Data sources keep their own licences and terms of use.
