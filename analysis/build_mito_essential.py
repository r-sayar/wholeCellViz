"""
build_mito_essential.py
========================
Generates results/mito_essential.js for the main viz Level 3.5.

For each of the 126 SUBGROUP pathways (reactome_mito_groups.tsv):
- Finds MitoCarta genes in that pathway (from Ensembl2Reactome_All_Levels.txt)
- Annotates each gene with essential role (catalyst, EC enzyme, kinase, TF, metabolic, core_essential)
- Computes detect_ess_neut / detect_ess_mono (fraction of essential genes detected in ≥10% of cells)
- Also fetches Reactome catalyst genes for pathways not yet in cache

Output: const MITO_ESSENTIAL = { "R-HSA-XXX": {
    catalyst_genes, metabolic_genes, enzyme_genes, kinase_genes, tf_genes, core_ess_genes,
    essential_genes, n_essential, detect_ess_neut, detect_ess_mono,
    genes (all mito genes in pathway), detect_neut, detect_mono
  }, ...}
"""
import csv, json, re, warnings
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests

warnings.filterwarnings("ignore")

ROOT = Path("/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization")
DATA = ROOT / "data"
DETECT_THRESH = 0.10

# ── 1. Load expression data ───────────────────────────────────────────────────
print("Loading expression data...")
ensembl2sym = {}
sym_data = {}   # sym -> (neut_mean, mono_mean, neut_detect, mono_detect)
with open(DATA / "ts_blood_celltype_means.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        sym = row["symbol"]
        ensembl2sym[row["ensembl"]] = sym
        sym_data[sym] = (
            float(row["neutrophil_mean"]),
            float(row["classical_mean"]),
            float(row["neutrophil_detect"]),
            float(row["classical_detect"]),
        )
print(f"  {len(sym_data)} genes with expression data")

# ── 2. Load essential genes ───────────────────────────────────────────────────
print("Loading essential genes...")
ess = json.loads((DATA / "essential_genes.json").read_text())
METABOLIC_ESSENTIAL = set(ess.get("metabolic_essential", []))
CORE_ESSENTIAL      = set(ess.get("core_essential", []))
EC_ENZYMES          = set(ess.get("ec_enzymes", []))
KINASES             = set(ess.get("kinases", []))
TFS                 = set(ess.get("tfs", []))
print(f"  metabolic={len(METABOLIC_ESSENTIAL)}, core={len(CORE_ESSENTIAL)}, "
      f"ec={len(EC_ENZYMES)}, kinases={len(KINASES)}, tfs={len(TFS)}")

# ── 3. Load MitoCarta genes ───────────────────────────────────────────────────
print("Loading MitoCarta 3.0 genes...")
mito_syms = set()
with open(DATA / "mitocarta3.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        sym = row.get("symbol", row.get("Symbol", "")).strip()
        if sym:
            mito_syms.add(sym)
print(f"  {len(mito_syms)} MitoCarta genes")

# ── 4. Load SUBGROUP pathway IDs from TSV ────────────────────────────────────
print("Loading SUBGROUP IDs from reactome_mito_groups.tsv...")
subgroup_ids = set()
with open(DATA / "reactome_mito_groups.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["subgroup_id"]:
            subgroup_ids.add(row["subgroup_id"])
print(f"  {len(subgroup_ids)} SUBGROUP pathway IDs")

# ── 5. Map pathway IDs → MitoCarta genes (from Ensembl2Reactome_All_Levels) ──
print("Building pathway → gene map from Ensembl2Reactome_All_Levels.txt...")
pid_to_genes = defaultdict(set)  # pid -> set of gene symbols
with open(DATA / "Ensembl2Reactome_All_Levels.txt") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6:
            continue
        ensembl, pid, url, pname, _, species = parts[:6]
        if species != "Homo sapiens" or not ensembl.startswith("ENSG"):
            continue
        if pid not in subgroup_ids:
            continue
        sym = ensembl2sym.get(ensembl)
        if sym and sym in mito_syms:
            pid_to_genes[pid].add(sym)

covered = sum(1 for pid in subgroup_ids if pid in pid_to_genes)
print(f"  {covered}/{len(subgroup_ids)} subgroups have ≥1 MitoCarta gene")

# ── 6. Fetch/load Reactome catalyst genes for SUBGROUP IDs ───────────────────
print("Loading/fetching Reactome catalyst genes...")
CACHE_FILE = DATA / "reactome_catalyst_cache.json"
catalyst_cache = {}
if CACHE_FILE.exists():
    catalyst_cache = json.loads(CACHE_FILE.read_text())

pids_to_fetch = [p for p in subgroup_ids if p not in catalyst_cache]
print(f"  {len(pids_to_fetch)} subgroup IDs not yet in catalyst cache — fetching...")

if pids_to_fetch:
    sess = requests.Session()
    sess.headers.update({"Accept": "application/json"})

    REACTION_CLASSES = {"Reaction", "BlackBoxEvent", "FailedReaction",
                        "Polymerisation", "Depolymerisation"}

    def fetch_reactions(pid):
        url = f"https://reactome.org/ContentService/data/pathway/{pid}/containedEvents"
        try:
            events = sess.get(url, timeout=20).json()
            if isinstance(events, list):
                return pid, [e["dbId"] for e in events
                             if isinstance(e, dict) and e.get("className") in REACTION_CLASSES]
        except Exception:
            pass
        return pid, []

    def fetch_ca_ids(rxn_dbId):
        url = f"https://reactome.org/ContentService/data/query/{rxn_dbId}"
        try:
            d = sess.get(url, timeout=15).json()
            if isinstance(d, dict):
                return rxn_dbId, [ca["dbId"] for ca in d.get("catalystActivity", [])
                                  if isinstance(ca, dict)]
        except Exception:
            pass
        return rxn_dbId, []

    def fetch_gene_from_ca(ca_dbId):
        url = f"https://reactome.org/ContentService/data/query/{ca_dbId}"
        try:
            d = sess.get(url, timeout=15).json()
            if not isinstance(d, dict):
                return ca_dbId, []
            pe = d.get("physicalEntity", {})
            if not isinstance(pe, dict):
                return ca_dbId, []
            names = pe.get("name", [])
            cls = pe.get("className", "")
            if names and cls in ("EntityWithAccessionedSequence", "GenomeEncodedEntity",
                                 "Protein", "RNA"):
                return ca_dbId, [names[0]]
            display = pe.get("displayName", "")
            if "[" in display:
                display = display.split("[")[0].strip()
            if " " not in display and display:
                return ca_dbId, [display]
        except Exception:
            pass
        return ca_dbId, []

    # Step A
    pid_to_rxns = {}
    with ThreadPoolExecutor(max_workers=10) as ex:
        for pid, rxns in ex.map(lambda p: fetch_reactions(p), pids_to_fetch):
            pid_to_rxns[pid] = rxns

    all_rxn_ids = list({r for rxns in pid_to_rxns.values() for r in rxns})
    print(f"  {len(all_rxn_ids)} unique reactions")

    # Step B
    rxn_to_ca = {}
    with ThreadPoolExecutor(max_workers=15) as ex:
        for rxn, cas in ex.map(lambda r: fetch_ca_ids(r), all_rxn_ids):
            rxn_to_ca[rxn] = cas

    all_ca_ids = list({ca for cas in rxn_to_ca.values() for ca in cas})
    print(f"  {len(all_ca_ids)} CatalystActivity objects")

    # Step C
    ca_to_genes = {}
    with ThreadPoolExecutor(max_workers=15) as ex:
        for ca, genes in ex.map(lambda c: fetch_gene_from_ca(c), all_ca_ids):
            ca_to_genes[ca] = genes

    for pid in pids_to_fetch:
        genes = set()
        for rxn in pid_to_rxns.get(pid, []):
            for ca in rxn_to_ca.get(rxn, []):
                genes.update(ca_to_genes.get(ca, []))
        catalyst_cache[pid] = sorted(genes)

    CACHE_FILE.write_text(json.dumps(catalyst_cache, indent=2))
    print(f"  Cache updated: {len(catalyst_cache)} pathways total")

# ── 7. Build per-subgroup essential gene stats ────────────────────────────────
print("Building essential gene stats per subgroup...")
result = {}

for pid in subgroup_ids:
    genes = sorted(pid_to_genes.get(pid, set()))
    if not genes:
        result[pid] = {
            "genes": [], "n_genes": 0,
            "detect_neut": None, "detect_mono": None,
            "catalyst_genes": [], "metabolic_genes": [], "enzyme_genes": [],
            "kinase_genes": [], "tf_genes": [], "core_ess_genes": [],
            "essential_genes": [], "n_essential": 0,
            "detect_ess_neut": None, "detect_ess_mono": None,
        }
        continue

    # Detection rates (all mito genes in pathway)
    expr_genes = [g for g in genes if g in sym_data]
    n_expr = len(expr_genes)
    dn = (sum(1 for g in expr_genes if sym_data[g][2] > DETECT_THRESH) / n_expr
          if n_expr else None)
    dm = (sum(1 for g in expr_genes if sym_data[g][3] > DETECT_THRESH) / n_expr
          if n_expr else None)

    # Essential gene intersections
    catalyst_g  = [g for g in catalyst_cache.get(pid, []) if g in mito_syms and g in sym_data]
    metabolic_g = [g for g in expr_genes if g in METABOLIC_ESSENTIAL]
    enzyme_g    = [g for g in expr_genes if g in EC_ENZYMES]
    kinase_g    = [g for g in expr_genes if g in KINASES]
    tf_g        = [g for g in expr_genes if g in TFS]
    core_g      = [g for g in expr_genes if g in CORE_ESSENTIAL]

    ess_set = sorted(set(catalyst_g) | set(metabolic_g) | set(enzyme_g)
                     | set(kinase_g) | set(tf_g) | set(core_g))
    n_ess = len(ess_set)

    den = (sum(1 for g in ess_set if sym_data[g][2] > DETECT_THRESH) / n_ess
           if n_ess else None)
    dem = (sum(1 for g in ess_set if sym_data[g][3] > DETECT_THRESH) / n_ess
           if n_ess else None)

    result[pid] = {
        "genes":            expr_genes,
        "n_genes":          n_expr,
        "detect_neut":      round(dn, 4) if dn is not None else None,
        "detect_mono":      round(dm, 4) if dm is not None else None,
        "catalyst_genes":   catalyst_g,
        "metabolic_genes":  metabolic_g,
        "enzyme_genes":     enzyme_g,
        "kinase_genes":     kinase_g,
        "tf_genes":         tf_g,
        "core_ess_genes":   core_g,
        "essential_genes":  ess_set,
        "n_essential":      n_ess,
        "detect_ess_neut":  round(den, 4) if den is not None else None,
        "detect_ess_mono":  round(dem, 4) if dem is not None else None,
    }

# ── 8. Write output ───────────────────────────────────────────────────────────
out_path = ROOT / "results" / "mito_essential.js"
out_path.write_text("const MITO_ESSENTIAL = " + json.dumps(result, indent=2) + ";\n")
print(f"\nWritten: {out_path}")

with_ess = sum(1 for v in result.values() if v["n_essential"] > 0)
with_cat = sum(1 for v in result.values() if v["catalyst_genes"])
print(f"  Subgroups with ≥1 essential gene: {with_ess}/{len(result)}")
print(f"  Subgroups with ≥1 Reactome catalyst: {with_cat}/{len(result)}")
print(f"  Sample (Aerobic respiration):")
r = result.get("R-HSA-1428517", {})
print(f"    n_genes={r.get('n_genes')}, n_essential={r.get('n_essential')}, "
      f"catalyst={r.get('catalyst_genes','?')[:3]}")
print(f"    detect_ess_neut={r.get('detect_ess_neut')}, detect_ess_mono={r.get('detect_ess_mono')}")
