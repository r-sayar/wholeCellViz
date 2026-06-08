"""
build_leaf_catalysts.py
=======================
For every leaf pathway in L3R_LEAVES (826 unique IDs):
  - Fetch catalyst genes from Reactome API (cache-backed)
  - Compute detect_cat_neut / detect_cat_mono (fraction of catalyst genes
    detected in ≥10% of blood cells, Tabula Sapiens)

Output: results/leaf_catalysts.js
  const LEAF_CATALYSTS = {
    "R-HSA-XXX": {
      cat_genes: ["GENE", ...],        // Reactome catalysts expressed in our data
      detect_cat_neut: 0.72,           // fraction detected in ≥10% of neutrophils
      detect_cat_mono: 0.85,           // fraction detected in ≥10% of monocytes
      n_cat: 3                         // total number of catalyst genes found
    }, ...
  }
"""
import csv, json, re, warnings
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests

warnings.filterwarnings("ignore")

ROOT = Path("/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization")
DATA = ROOT / "data"
DETECT_THRESH = 0.10
REACTION_CLASSES = {"Reaction", "BlackBoxEvent", "FailedReaction",
                    "Polymerisation", "Depolymerisation"}

# ── 1. Expression data ────────────────────────────────────────────────────────
print("Loading expression data...")
ensembl2sym = {}
sym_data = {}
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
print(f"  {len(sym_data)} genes")

# ── 2. Extract leaf pathway IDs from HTML ─────────────────────────────────────
print("Extracting leaf pathway IDs from transcriptome_multilevel_viz.html...")
html = (ROOT / "results" / "transcriptome_multilevel_viz.html").read_text()
m = re.search(r'const L3R_LEAVES = ({.*?});', html, re.DOTALL)
leaves_data = json.loads(m.group(1))

all_leaf_ids = set()
for leaves in leaves_data.values():
    for leaf in leaves:
        all_leaf_ids.add(leaf["id"])
print(f"  {len(all_leaf_ids)} unique leaf pathway IDs across {len(leaves_data)} subgroups")

# ── 3. Load/extend catalyst cache ─────────────────────────────────────────────
CACHE_FILE = DATA / "reactome_catalyst_cache.json"
catalyst_cache = {}
if CACHE_FILE.exists():
    catalyst_cache = json.loads(CACHE_FILE.read_text())
    print(f"Catalyst cache: {len(catalyst_cache)} pathways cached")

to_fetch = [pid for pid in all_leaf_ids if pid not in catalyst_cache]
print(f"Need to fetch: {len(to_fetch)} leaf pathways")

if to_fetch:
    sess = requests.Session()
    sess.headers.update({"Accept": "application/json"})

    def get_reactions(pid):
        url = f"https://reactome.org/ContentService/data/pathway/{pid}/containedEvents"
        try:
            events = sess.get(url, timeout=20).json()
            if isinstance(events, list):
                return pid, [e["dbId"] for e in events
                             if isinstance(e, dict) and e.get("className") in REACTION_CLASSES]
        except Exception:
            pass
        return pid, []

    def get_ca_ids(rxn_dbId):
        url = f"https://reactome.org/ContentService/data/query/{rxn_dbId}"
        try:
            d = sess.get(url, timeout=15).json()
            if isinstance(d, dict):
                return rxn_dbId, [ca["dbId"] for ca in d.get("catalystActivity", [])
                                  if isinstance(ca, dict)]
        except Exception:
            pass
        return rxn_dbId, []

    def get_gene_from_ca(ca_dbId):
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
            if display and " " not in display:
                return ca_dbId, [display]
        except Exception:
            pass
        return ca_dbId, []

    # Step A: reactions per leaf pathway
    print(f"  Step A: fetching reactions for {len(to_fetch)} leaf pathways...")
    pid_to_rxns = {}
    with ThreadPoolExecutor(max_workers=15) as ex:
        futs = {ex.submit(get_reactions, pid): pid for pid in to_fetch}
        for i, f in enumerate(as_completed(futs), 1):
            pid, rxns = f.result()
            pid_to_rxns[pid] = rxns
            if i % 100 == 0 or i == len(to_fetch):
                print(f"    {i}/{len(to_fetch)} pathways")

    all_rxn_ids = list({r for rxns in pid_to_rxns.values() for r in rxns})
    print(f"  Found {len(all_rxn_ids)} unique reactions")

    # Step B: CA IDs per reaction
    print(f"  Step B: fetching catalyst activity IDs for {len(all_rxn_ids)} reactions...")
    rxn_to_ca = {}
    with ThreadPoolExecutor(max_workers=20) as ex:
        futs = {ex.submit(get_ca_ids, rxn): rxn for rxn in all_rxn_ids}
        for i, f in enumerate(as_completed(futs), 1):
            rxn, cas = f.result()
            rxn_to_ca[rxn] = cas
            if i % 500 == 0 or i == len(all_rxn_ids):
                print(f"    {i}/{len(all_rxn_ids)} reactions")

    all_ca_ids = list({ca for cas in rxn_to_ca.values() for ca in cas})
    print(f"  Found {len(all_ca_ids)} unique CatalystActivity objects")

    # Step C: gene symbols from CA objects
    print(f"  Step C: fetching gene symbols from {len(all_ca_ids)} CA objects...")
    ca_to_genes = {}
    with ThreadPoolExecutor(max_workers=20) as ex:
        futs = {ex.submit(get_gene_from_ca, ca): ca for ca in all_ca_ids}
        for i, f in enumerate(as_completed(futs), 1):
            ca, genes = f.result()
            ca_to_genes[ca] = genes
            if i % 500 == 0 or i == len(all_ca_ids):
                print(f"    {i}/{len(all_ca_ids)} CA objects")

    # Assemble: leaf pathway → catalyst genes
    for pid in to_fetch:
        genes = set()
        for rxn in pid_to_rxns.get(pid, []):
            for ca in rxn_to_ca.get(rxn, []):
                genes.update(ca_to_genes.get(ca, []))
        catalyst_cache[pid] = sorted(genes)

    CACHE_FILE.write_text(json.dumps(catalyst_cache, indent=2))
    print(f"  Cache saved: {len(catalyst_cache)} pathways total")

# ── 4. Compute detection rates per leaf pathway ───────────────────────────────
print("Computing detection rates per leaf pathway...")
result = {}
n_with_cats = 0

for pid in all_leaf_ids:
    raw_cats = catalyst_cache.get(pid, [])
    # Filter to genes present in our expression data
    cat_genes = [g for g in raw_cats if g in sym_data]

    if not cat_genes:
        result[pid] = {
            "cat_genes": [],
            "detect_cat_neut": None,
            "detect_cat_mono": None,
            "n_cat": 0,
        }
        continue

    n_with_cats += 1
    n = len(cat_genes)
    dn = sum(1 for g in cat_genes if sym_data[g][2] > DETECT_THRESH) / n
    dm = sum(1 for g in cat_genes if sym_data[g][3] > DETECT_THRESH) / n

    result[pid] = {
        "cat_genes":       cat_genes,
        "detect_cat_neut": round(dn, 4),
        "detect_cat_mono": round(dm, 4),
        "n_cat":           n,
    }

print(f"  Leaf pathways with ≥1 catalyst gene: {n_with_cats}/{len(all_leaf_ids)}")

# ── 5. Write output ───────────────────────────────────────────────────────────
out = ROOT / "results" / "leaf_catalysts.js"
out.write_text("const LEAF_CATALYSTS = " + json.dumps(result, indent=2) + ";\n")
print(f"\nWritten: {out}")
print(f"  {n_with_cats} leaf pathways with catalyst genes")
print(f"  Sample:")
for pid, v in list(result.items())[:3]:
    if v["n_cat"] > 0:
        print(f"    {pid}: n_cat={v['n_cat']}, detect_mono={v['detect_cat_mono']}, "
              f"genes={v['cat_genes'][:3]}")
