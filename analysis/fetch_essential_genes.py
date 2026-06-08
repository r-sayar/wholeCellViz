"""
fetch_essential_genes.py
========================
Classifies genes as "essential" to their pathways using 4+ approaches:

1. Reactome catalyst roles     — API: genes that ACT as catalysts in ≥1 reaction
2. Human-GEM metabolic model   — GPR Ensembl IDs: metabolic enzyme genes
3. Core essential genes        — Hart et al. CEGv2 (684 pan-essential genes,
                                 gold-standard alternative to DepMap which requires login)
4. OmniPath enzyme roles       — UniProt EC-annotated enzymes + kinases (KinaseExtra)
                                 + TFs (CollecTRI)

Non-metabolic coverage: kinases + TFs cover signaling and transcription pathways.

Output: data/essential_genes.json
  {
    "reactome_catalysts": { "R-HSA-XXX": ["GENE", ...] },  # per-pathway
    "metabolic_essential": ["GENE", ...],                   # Human-GEM GPR genes
    "core_essential": ["GENE", ...],                        # Hart CEGv2 pan-essential
    "ec_enzymes": ["GENE", ...],                            # UniProt EC-annotated
    "kinases": ["GENE", ...],                               # OmniPath KinaseExtra
    "tfs": ["GENE", ...],                                   # OmniPath CollecTRI
    "any_essential": ["GENE", ...]                          # union of all
  }
"""
import json, time, warnings
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path("/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization")
DATA = ROOT / "data"
OUT  = DATA / "essential_genes.json"

# ── 0. Load pathway IDs from existing data ────────────────────────────────────
print("Loading pathway IDs from cyto_reactome_data.js...")
raw = (ROOT / "results" / "cyto_reactome_data.js").read_text()
compartment_data = json.loads(raw.split("=", 1)[1].rstrip(";\n"))

all_pids = set()
for comp, pathways in compartment_data.items():
    for p in pathways:
        all_pids.add(p["id"])

print(f"  {len(all_pids)} unique pathway IDs across {len(compartment_data)} compartments")

# ── 1. Reactome catalyst roles (API) ─────────────────────────────────────────
print("\n── APPROACH 1: Reactome catalyst roles ──────────────────────────────")

CACHE_FILE = DATA / "reactome_catalyst_cache.json"

def fetch_reactions_for_pathway(pid, session):
    """Get all direct reaction dbIds in a pathway."""
    REACTION_CLASSES = {"Reaction", "BlackBoxEvent", "FailedReaction",
                        "Polymerisation", "Depolymerisation"}
    url = f"https://reactome.org/ContentService/data/pathway/{pid}/containedEvents"
    try:
        events = session.get(url, timeout=20).json()
        if isinstance(events, list):
            return [e["dbId"] for e in events
                    if isinstance(e, dict) and e.get("className") in REACTION_CLASSES]
    except Exception:
        pass
    return []

def fetch_ca_ids_for_reaction(rxn_dbId, session):
    """Get CatalystActivity dbIds from a reaction."""
    url = f"https://reactome.org/ContentService/data/query/{rxn_dbId}"
    try:
        d = session.get(url, timeout=15).json()
        if isinstance(d, dict):
            return [ca["dbId"] for ca in d.get("catalystActivity", [])
                    if isinstance(ca, dict) and "dbId" in ca]
    except Exception:
        pass
    return []

def fetch_gene_from_ca(ca_dbId, session):
    """Get gene symbol(s) from a CatalystActivity physical entity."""
    url = f"https://reactome.org/ContentService/data/query/{ca_dbId}"
    try:
        d = session.get(url, timeout=15).json()
        if not isinstance(d, dict):
            return []
        pe = d.get("physicalEntity", {})
        if not isinstance(pe, dict):
            return []
        # For simple proteins: name[0] is gene symbol
        names = pe.get("name", [])
        cls = pe.get("className", "")
        if names and cls in ("EntityWithAccessionedSequence", "GenomeEncodedEntity",
                             "Protein", "RNA"):
            return [names[0]]
        # For complexes/sets: try displayName parsing (imprecise but usable)
        display = pe.get("displayName", "")
        if "[" in display:
            display = display.split("[")[0].strip()
        # Multi-word display names are complex names, not single genes — skip
        if " " not in display and display:
            return [display]
    except Exception:
        pass
    return []


# Try loading cache
catalyst_cache = {}
if CACHE_FILE.exists():
    catalyst_cache = json.loads(CACHE_FILE.read_text())
    print(f"  Loaded cache: {len(catalyst_cache)} pathways cached")

pids_to_fetch = [p for p in all_pids if p not in catalyst_cache]
print(f"  Pathways to fetch: {len(pids_to_fetch)} (of {len(all_pids)} total)")

if pids_to_fetch:
    sess = requests.Session()
    sess.headers.update({"Accept": "application/json"})

    # Step A: Get reaction IDs for all uncached pathways
    print("  Step A: Fetching reactions per pathway...")
    pid_to_rxns = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_reactions_for_pathway, pid, sess): pid
                for pid in pids_to_fetch}
        for i, f in enumerate(as_completed(futs), 1):
            pid = futs[f]
            rxns = f.result()
            pid_to_rxns[pid] = rxns
            if i % 20 == 0 or i == len(pids_to_fetch):
                print(f"    {i}/{len(pids_to_fetch)} pathways done")

    all_rxn_ids = list({r for rxns in pid_to_rxns.values() for r in rxns})
    print(f"  Found {len(all_rxn_ids)} unique reactions")

    # Step B: Get CatalystActivity IDs from each reaction
    print("  Step B: Fetching catalyst activity IDs per reaction...")
    rxn_to_ca = {}
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(fetch_ca_ids_for_reaction, rxn, sess): rxn
                for rxn in all_rxn_ids}
        for i, f in enumerate(as_completed(futs), 1):
            rxn = futs[f]
            cas = f.result()
            rxn_to_ca[rxn] = cas
            if i % 100 == 0 or i == len(all_rxn_ids):
                print(f"    {i}/{len(all_rxn_ids)} reactions done")

    all_ca_ids = list({ca for cas in rxn_to_ca.values() for ca in cas})
    print(f"  Found {len(all_ca_ids)} unique CatalystActivity objects")

    # Step C: Get gene symbol from each CatalystActivity
    print("  Step C: Fetching gene symbols from CatalystActivity objects...")
    ca_to_genes = {}
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(fetch_gene_from_ca, ca, sess): ca
                for ca in all_ca_ids}
        for i, f in enumerate(as_completed(futs), 1):
            ca = futs[f]
            genes = f.result()
            ca_to_genes[ca] = genes
            if i % 100 == 0 or i == len(all_ca_ids):
                print(f"    {i}/{len(all_ca_ids)} CA objects done")

    # Assemble: pathway → catalyst genes
    for pid in pids_to_fetch:
        genes = set()
        for rxn in pid_to_rxns.get(pid, []):
            for ca in rxn_to_ca.get(rxn, []):
                genes.update(ca_to_genes.get(ca, []))
        catalyst_cache[pid] = sorted(genes)

    # Save cache
    CACHE_FILE.write_text(json.dumps(catalyst_cache, indent=2))
    print(f"  Cache saved: {len(catalyst_cache)} pathways")

reactome_catalysts = catalyst_cache
non_empty = sum(1 for g in reactome_catalysts.values() if g)
print(f"  Pathways with ≥1 catalyst gene: {non_empty}/{len(reactome_catalysts)}")


# ── 2. Human-GEM metabolic model (GPR gene regex, no COBRApy needed) ─────────
print("\n── APPROACH 2: Human-GEM metabolic model (GPR essential genes) ──────")

import re as _re

HUMAN1_URL = (
    "https://github.com/SysBioChalmers/Human-GEM/"
    "raw/v1.19.0/model/Human-GEM.xml"
)
HUMAN1_CACHE = DATA / "Human-GEM-v119.xml"

try:
    if not HUMAN1_CACHE.exists():
        print("  Downloading Human-GEM v1.19 SBML (~43 MB)...")
        with requests.get(HUMAN1_URL, stream=True, timeout=180) as r:
            r.raise_for_status()
            with open(HUMAN1_CACHE, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
        print("  Downloaded.")

    print("  Parsing GPR Ensembl IDs from XML (no COBRA needed)...")
    xml_text = HUMAN1_CACHE.read_text(errors="ignore")
    ensembl_ids = set(_re.findall(r'fbc:geneProduct="(ENSG\d+)"', xml_text))
    print(f"  GPR Ensembl IDs: {len(ensembl_ids)}")

    # Map Ensembl → gene symbol using our expression data
    import csv
    e2sym = {}
    with open(DATA / "ts_blood_celltype_means.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            e2sym[row["ensembl"]] = row["symbol"]

    metabolic_essential = sorted({e2sym[e] for e in ensembl_ids if e in e2sym})
    missing = len(ensembl_ids) - len({e for e in ensembl_ids if e in e2sym})
    print(f"  Mapped to symbols: {len(metabolic_essential)} "
          f"({missing} Ensembl IDs not in expression table)")

except Exception as e:
    print(f"  SKIPPED (error: {e})")
    metabolic_essential = []


# ── 3. Core essential genes — Hart et al. CEGv2 ──────────────────────────────
# DepMap requires login. CEGv2 = 684 gold-standard pan-essential genes from
# CRISPR screens across multiple cell lines (Hart et al. 2015, Genome Res.)
print("\n── APPROACH 3: Hart CEGv2 core essential genes ───────────────────────")

CEG_URL = "https://raw.githubusercontent.com/hart-lab/BAGEL/master/CEGv2.txt"
core_essential = []

try:
    r = requests.get(CEG_URL, timeout=20)
    r.raise_for_status()
    lines = r.text.splitlines()
    # Format: GENE\tHGNC_ID\tENTREZ_ID (header on first line)
    core_essential = sorted(
        line.split("\t")[0].strip()
        for line in lines[1:]
        if line.strip() and "\t" in line
    )
    print(f"  CEGv2 core essential genes: {len(core_essential)}")
    print(f"  Sample: {core_essential[:6]}")
except Exception as e:
    print(f"  SKIPPED (error: {e})")
    core_essential = []


# ── 4. OmniPath: kinases + TFs + EC enzymes ─────────────────────────────────
print("\n── APPROACH 4: OmniPath kinases / TFs + UniProt EC enzymes ──────────")

kinases, tfs = set(), set()

try:
    import omnipath as op

    print("  Fetching KinaseExtra (kinase-substrate interactions)...")
    kin_df = op.interactions.KinaseExtra().get()
    kinases = set(kin_df["source"].dropna())
    print(f"  Kinases: {len(kinases)}")

    print("  Fetching CollecTRI (TF-target interactions)...")
    tf_df = op.interactions.CollecTRI().get()
    tfs = set(tf_df["source"].dropna())
    print(f"  TFs: {len(tfs)}")

except Exception as e:
    print(f"  OmniPath error: {e}")

# UniProt EC enzymes (human, reviewed) — paginated bulk query
ec_enzymes = set()
try:
    print("  Fetching UniProt EC-annotated human proteins (reviewed only)...")
    import re as _re2
    next_url = (
        "https://rest.uniprot.org/uniprotkb/search"
        "?query=organism_id:9606+AND+reviewed:true+AND+ec:*"
        "&format=tsv&fields=gene_names,ec&size=500"
    )
    page = 0
    while next_url:
        r = requests.get(next_url, timeout=30)
        lines = r.text.splitlines()
        for line in lines[1:]:           # skip header
            gene_field = line.split("\t")[0].strip()
            primary = gene_field.split()[0] if gene_field else ""
            if primary:
                ec_enzymes.add(primary)
        # Pagination via Link header: <url>; rel="next"
        link = r.headers.get("Link", "")
        m = _re2.search(r'<([^>]+)>;\s*rel="next"', link)
        next_url = m.group(1) if m else None
        page += 1
        if page % 5 == 0:
            print(f"    Page {page}: {len(ec_enzymes)} EC genes so far...")
    print(f"  UniProt EC enzymes: {len(ec_enzymes)}")
except Exception as e:
    print(f"  UniProt error: {e}")


# ── 5. Assemble union ─────────────────────────────────────────────────────────
print("\n── Assembling results ────────────────────────────────────────────────")

all_cats = set()
for genes in reactome_catalysts.values():
    all_cats.update(genes)

any_essential = sorted(
    all_cats
    | set(metabolic_essential)
    | set(core_essential)
    | ec_enzymes
    | kinases
    | tfs
)

result = {
    "reactome_catalysts":  {k: v for k, v in reactome_catalysts.items() if v},
    "metabolic_essential": sorted(metabolic_essential),
    "core_essential":      sorted(core_essential),
    "ec_enzymes":          sorted(ec_enzymes),
    "kinases":             sorted(kinases),
    "tfs":                 sorted(tfs),
    "any_essential":       any_essential,
}

OUT.write_text(json.dumps(result, indent=2))
print(f"\nWritten: {OUT}")
print(f"  reactome_catalysts: {len(result['reactome_catalysts'])} pathways with genes")
print(f"  metabolic_essential (Human-GEM GPR): {len(result['metabolic_essential'])}")
print(f"  core_essential (Hart CEGv2): {len(result['core_essential'])}")
print(f"  ec_enzymes (UniProt): {len(result['ec_enzymes'])}")
print(f"  kinases (OmniPath): {len(result['kinases'])}")
print(f"  tfs (CollecTRI): {len(result['tfs'])}")
print(f"  any_essential (union): {len(result['any_essential'])}")
