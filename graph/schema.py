"""Node type and edge type constants for the gene target knowledge graph."""

# ── Node types ─────────────────────────────────────────────────────────────────
NODE_GENE      = "gene"
NODE_DRUG      = "drug"
NODE_PATHWAY   = "pathway"
NODE_DISEASE   = "disease"
NODE_TISSUE    = "tissue"
NODE_CELL_TYPE = "cell_type"

# ── Edge types ─────────────────────────────────────────────────────────────────
EDGE_ASSOCIATED_WITH       = "associated_with"       # gene → disease
EDGE_TARGETS               = "targets"               # drug → gene
EDGE_INHIBITS              = "inhibits"              # drug → gene
EDGE_ACTIVATES             = "activates"             # drug → gene
EDGE_MODULATES             = "modulates"             # drug → gene (catch-all)
EDGE_PARTICIPATES_IN       = "participates_in"       # gene → pathway
EDGE_INTERACTS_WITH        = "interacts_with"        # gene → gene (PPI)
EDGE_EXPRESSED_IN          = "expressed_in"          # gene → tissue
EDGE_EXPRESSED_IN_CELLTYPE = "expressed_in_celltype" # gene → cell_type
EDGE_INDICATED_FOR         = "indicated_for"         # drug → disease
EDGE_IMPLICATED_IN         = "implicated_in"         # pathway → disease (derived)

# ── Source databases ───────────────────────────────────────────────────────────
DB_OPEN_TARGETS = "open_targets"
DB_REACTOME     = "reactome"
DB_DGIDB        = "dgidb"
DB_CHEMBL       = "chembl"
DB_OMNIPATH     = "omnipath"
DB_HPA_IHC      = "hpa_ihc"
DB_HPA_MS       = "hpa_ms"
DB_GTEX         = "gtex"

# ── Clinical stage → evidence weight ───────────────────────────────────────────
# Single source of truth: used for drug→gene / drug→disease edge scores at
# ingest (ingestion/build_ot_bulk.py) and for the drug term of chain_score
# (graph/chains.py). Keep them in one place so the two scales cannot drift.
PHASE_SCORE = {
    "APPROVED": 1.0, "APPROVAL": 1.0, "PHASE_4": 0.9, "PHASE_3": 0.8,
    "PHASE_2": 0.6, "PHASE_1": 0.5, "PRECLINICAL": 0.3,
}

# ── Broad disease terms excluded from the chain disease layer ─────────────────
# Grouping terms ("cancer", "neoplasm") and trait roots ("protein measurement")
# score highly for many genes and would take top-K disease slots from specific
# indications. Rule: every Open Targets therapeutic-area root, plus any term
# with >= 750 descendants in the OT 26.03 disease ontology, restricted to terms
# present in the KG. Frozen here (name, descendant count) for reviewability.
# Applied in graph/chains.extract_chains only; the Disease tab and
# compute_top_stats still show these associations.
BROAD_DISEASE_TERMS = frozenset({
    "EFO_0004747",        # protein measurement (20,630)
    "EFO_0000508",        # genetic disorder (11,219)
    "OBA_VT0005416",      # blood protein amount (7,687)
    "HP_0000118",         # Phenotypic abnormality (6,057)
    "EFO_0000618",        # nervous system disease (4,679)
    "EFO_0000616",        # neoplasm (3,446)
    "EFO_0009676",        # musculoskeletal system disease (3,117)
    "EFO_0009386",        # central nervous system disease (2,840)
    "EFO_0004725",        # metabolite measurement (2,217)
    "OTAR_0000020",       # nutritional or metabolic disease (2,210)
    "EFO_0000589",        # metabolic disease (2,209)
    "EFO_0002461",        # skeletal system disease (2,179)
    "MONDO_0004992",      # cancer (1,760)
    "MONDO_0019052",      # inborn errors of metabolism (1,728)
    "EFO_0004260",        # bone disease (1,722)
    "EFO_0001379",        # endocrine system disease (1,466)
    "MONDO_0024458",      # disorder of visual system (1,454)
    "EFO_0003966",        # eye disease (1,358)
    "EFO_0010282",        # gastrointestinal disease (1,347)
    "EFO_0000540",        # immune system disease (1,288)
    "HP_0000707",         # Abnormality of the nervous system (1,279)
    "HP_0000924",         # Abnormality of the skeletal system (1,251)
    "EFO_0000512",        # reproductive system disease (1,236)
    "HP_0011842",         # Abnormal skeletal morphology (1,236)
    "EFO_0000319",        # cardiovascular disease (1,220)
    "EFO_0000701",        # skin disease (1,219)
    "EFO_0005803",        # hematologic disease (1,159)
    "EFO_0005774",        # brain disease (1,152)
    "EFO_0005772",        # neurodegenerative disease (962)
    "EFO_0004529",        # lipid measurement (891)
    "EFO_0005741",        # infectious disease (890)
    "EFO_0004149",        # neuropathy (843)
    "EFO_1001902",        # neuromuscular disease (834)
    "EFO_0000313",        # carcinoma (800)
    "EFO_0009690",        # urinary system disease (762)
    "MONDO_0002025",      # psychiatric disorder (369)
    "MONDO_0021205",      # disorder of ear (70)
    "EFO_0002571",        # medical procedure (60)
})

# ── Vis colours per node type (Okabe-Ito palette) ─────────────────────────────
NODE_COLORS = {
    NODE_GENE:      "#0072B2",
    NODE_DRUG:      "#D55E00",
    NODE_PATHWAY:   "#009E73",
    NODE_DISEASE:   "#E69F00",
    NODE_TISSUE:    "#56B4E9",
    NODE_CELL_TYPE: "#CC79A7",
}

# ── Pre-compute seed list (20 common drug targets) ─────────────────────────────
SEED_GENES = [
    "EGFR", "KRAS", "TP53", "BRAF", "PIK3CA",
    "MYC",  "PTEN", "CDK4", "CDK6", "ALK",
    "RET",  "MET",  "AR",   "ESR1", "ERBB2",
    "BRCA1","BRCA2","ABL1", "JAK2", "PDE4B",
]
