#!/usr/bin/env python3
"""
Build Reactome data for all cell types (generalized version).
- Expression summary: ts_blood_celltype_means_all.tsv
- Reactome pathway membership: Ensembl2Reactome_All_Levels.txt
- Essential gene annotation: data/essential_genes.json
"""
import csv, json, re, warnings, os, sys
from collections import defaultdict
import numpy as np
import pandas as pd
import decoupler as dc

warnings.filterwarnings("ignore")

ROOT = "/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization"

# ── Load essential genes ─────────────────────────────────────────────────────
_ess_path = f"{ROOT}/data/essential_genes.json"
try:
    _ess = json.loads(open(_ess_path).read())
    REACTOME_CATALYSTS  = _ess.get("reactome_catalysts", {})
    METABOLIC_ESSENTIAL = set(_ess.get("metabolic_essential", []))
    CORE_ESSENTIAL      = set(_ess.get("core_essential", []))
    EC_ENZYMES          = set(_ess.get("ec_enzymes", []))
    KINASES             = set(_ess.get("kinases", []))
    TFS                 = set(_ess.get("tfs", []))
    ANY_ESSENTIAL       = set(_ess.get("any_essential", []))
    print(f"Essential genes loaded: {len(ANY_ESSENTIAL)}")
except FileNotFoundError:
    print("WARNING: essential_genes.json not found")
    REACTOME_CATALYSTS = {}; METABOLIC_ESSENTIAL = set(); CORE_ESSENTIAL = set()
    EC_ENZYMES = set(); KINASES = set(); TFS = set(); ANY_ESSENTIAL = set()

COMPARTMENTS = [
    ("cytosol",       r"cytosol|cytoplasm"),
    ("nucleus",       r"nucleus|nuclear|nucleolus|nucleoplasm"),
    ("extracellular", r"extracellular"),
    ("er",            r"endoplasmic.reticulum|\bER\b"),
    ("golgi",         r"golgi"),
    ("membrane",      r"plasma.membrane|cell.membrane"),
    ("lysosome",      r"lysosom"),
    ("mitochondria",  r"mitochondri"),
]

# ── 1. Load expression data ──────────────────────────────────────────────────
# Try the fast path (Reactome genes only) first, then fall back to full extraction
expr_files = [
    f"{ROOT}/data/reactome_genes_celltype_means.tsv",
    f"{ROOT}/data/ts_blood_celltype_means_all.tsv",
]

expr_file = None
for f in expr_files:
    if os.path.exists(f):
        expr_file = f
        break

if not expr_file:
    print("ERROR: Expression file not found. Run extraction script first.")
    sys.exit(1)

print(f"Loading expression data from {expr_file}...")

# Read header to find cell type columns
with open(expr_file) as f:
    header = f.readline().strip().split("\t")

# Cell type names are column pairs: ct_mean, ct_detect
cell_types = []
col_pairs = {}  # ct -> (mean_col, detect_col, mean_idx, detect_idx)

for col_name in header:
    if col_name.endswith("_mean"):
        ct_name = col_name[:-5]  # Remove "_mean"
        # Check if corresponding detect column exists
        detect_col = f"{ct_name}_detect"
        if detect_col in header:
            mean_idx = header.index(col_name)
            detect_idx = header.index(detect_col)
            col_pairs[ct_name] = (col_name, detect_col, mean_idx, detect_idx)
            if ct_name not in cell_types:
                cell_types.append(ct_name)

print(f"Cell types found: {len(cell_types)}")
for ct in sorted(cell_types):
    print(f"  - {ct}")

# Load expression data
ensembl2sym = {}
sym_data = {}  # symbol -> {ct: (mean, detect), ...}

with open(expr_file) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        sym = row["symbol"]
        ensembl2sym[row["ensembl"]] = sym
        ct_values = {}
        for ct_name in cell_types:
            mean_col, detect_col, _, _ = col_pairs[ct_name]
            ct_values[ct_name] = (
                float(row[mean_col]),
                float(row[detect_col]),
            )
        sym_data[sym] = ct_values

print(f"Expression genes: {len(sym_data)}")

# ── 1b. Build expression matrix for ULM (per cell type) ──────────────────────
print(f"\nBuilding expression matrices for ULM...")

ulm_results = {}  # ct -> {pid -> {"ulm": value}}

all_syms = sorted(sym_data)

for ct_name in sorted(cell_types):
    print(f"  Building ULM matrix for {ct_name}...")

    # Create single-sample expression vector
    expr_vals = [sym_data[g][ct_name][0] for g in all_syms]
    expr_mat = pd.DataFrame(
        {ct_name: expr_vals},
        index=all_syms,
    ).T  # shape (1, N_genes)

    # Store for ULM computation later (per compartment)
    # For now, just store the expression vector
    ulm_results[ct_name] = {
        "matrix": expr_mat,
        "genes": all_syms,
    }

# ── 2. Load Reactome pathway membership ──────────────────────────────────────
print(f"\nLoading Reactome pathways...")

pdata = {k: defaultdict(lambda: {"name":"","url":"","all":set(),"expr":set()})
         for k,_ in COMPARTMENTS}
regexes = [(k, re.compile(pat, re.I)) for k,pat in COMPARTMENTS]

with open(f"{ROOT}/data/Ensembl2Reactome_All_Levels.txt") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6: continue
        ensembl, pid, url, pname, _, species = parts[:6]
        if species != "Homo sapiens" or not ensembl.startswith("ENSG"): continue
        for k, rx in regexes:
            if not rx.search(pname): continue
            rec = pdata[k][pid]
            rec["name"] = pname; rec["url"] = url
            rec["all"].add(ensembl)
            sym = ensembl2sym.get(ensembl)
            if sym: rec["expr"].add(sym)

# ── 3. Summarize per compartment ─────────────────────────────────────────────
DETECT_THRESH = 0.10

all_data = {}

for k, _ in COMPARTMENTS:
    print(f"\n{k}: {len(pdata[k])} pathways...")

    # Compute ULM for all cell types and pathways
    pid_to_genes = {pid: list(rec["expr"]) for pid, rec in pdata[k].items() if rec["expr"]}

    ulm_scores = {}  # {ct_name: {pid -> t_value}}
    for ct_name in sorted(cell_types):
        print(f"  Computing ULM for {ct_name}...")
        rows = [
            (pid, gene, 1.0)
            for pid, genes in pid_to_genes.items()
            for gene in genes
            if gene in sym_data
        ]
        if rows:
            net = pd.DataFrame(rows, columns=["source", "target", "weight"])
            net = net[net["target"].isin(ulm_results[ct_name]["genes"])]
            if not net.empty:
                try:
                    scores, _ = dc.run_ulm(
                        mat=ulm_results[ct_name]["matrix"],
                        net=net,
                        verbose=False
                    )
                    ulm_scores[ct_name] = {
                        pid: round(float(scores.loc[ct_name, pid]), 3)
                        for pid in scores.columns
                    }
                except Exception as e:
                    print(f"    ULM error: {e}")
                    ulm_scores[ct_name] = {}

    results = []
    for pid, rec in pdata[k].items():
        expr_genes = list(rec["expr"])
        if not expr_genes: continue

        n_total = len(rec["all"]); n_expr = len(expr_genes)

        # Build result dict with all cell type values
        result = {
            "id":       pid,
            "name":     rec["name"],
            "url":      rec["url"],
            "ng_total": n_total,
            "ng_expr":  n_expr,
            "cyto_frac": round(n_expr / n_total, 4),
        }

        # Add per-cell-type values
        for ct_name in sorted(cell_types):
            mean_val = sum(sym_data[g][ct_name][0] for g in expr_genes)
            detect_val = sum(1 for g in expr_genes if sym_data[g][ct_name][1] > DETECT_THRESH) / n_expr

            # Sanitize column name
            ct_col = ct_name.replace("_", "")
            result[f"{ct_col}"] = round(mean_val, 3)
            result[f"{ct_col}_detect"] = round(detect_val, 4)

            # Add ULM if available
            ulm_val = ulm_scores.get(ct_name, {}).get(pid)
            if ulm_val is not None:
                result[f"{ct_col}_ulm"] = ulm_val

        # Essential gene analysis (same for all cell types)
        catalyst_g  = [g for g in REACTOME_CATALYSTS.get(pid, []) if g in sym_data]
        metabolic_g = [g for g in expr_genes if g in METABOLIC_ESSENTIAL]
        core_g      = [g for g in expr_genes if g in CORE_ESSENTIAL]
        enzyme_g    = [g for g in expr_genes if g in EC_ENZYMES]
        kinase_g    = [g for g in expr_genes if g in KINASES]
        tf_g        = [g for g in expr_genes if g in TFS]

        ess_set = sorted(set(catalyst_g) | set(metabolic_g) | set(core_g)
                        | set(enzyme_g) | set(kinase_g) | set(tf_g))
        n_ess = len(ess_set)

        result["genes"] = sorted(expr_genes)
        result["essential_genes"] = ess_set
        result["n_essential"] = n_ess

        results.append(result)

    # Sort by total expression across all cell types
    total_expr = {}
    for r in results:
        total = 0
        for ct_name in sorted(cell_types):
            ct_col = ct_name.replace("_", "")
            total += r.get(ct_col, 0)
        total_expr[r["id"]] = total

    results.sort(key=lambda x: -total_expr.get(x["id"], 0))
    all_data[k] = results

    print(f"  {len(results)} pathways written")

# ── 4. Write output ──────────────────────────────────────────────────────────
out = f"{ROOT}/results/cyto_reactome_data_all_celltypes.js"
with open(out, "w") as f:
    f.write("const COMPARTMENT_DATA_ALL = " + json.dumps(all_data, separators=(",", ":")) + ";\n")

print(f"\nOutput: {out}")
print(f"Compartments: {len(all_data)}")
print(f"Cell types: {len(cell_types)}")
