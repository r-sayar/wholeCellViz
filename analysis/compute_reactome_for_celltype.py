#!/usr/bin/env python3
"""
Compute Reactome pathway expression for a specific cell type.
Utility for generating bar chart data on demand.

Usage:
  python3 compute_reactome_for_celltype.py neutrophil
  python3 compute_reactome_for_celltype.py "classical monocyte"
  python3 compute_reactome_for_celltype.py macrophage
"""
import sys
import csv
import json
import re
from collections import defaultdict
import numpy as np
import pandas as pd

ROOT = "/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization"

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

def sanitize_ct_name(ct):
    """Convert cell type name to column name in expression file."""
    return ct.lower().replace(", ", "_").replace(" ", "_").replace("-", "")

def compute_for_celltype(cell_type_name):
    """
    Compute Reactome pathway expression for a given cell type.
    Returns dict: {compartment: [pathway dicts]}
    """

    # Load expression data
    expr_file = f"{ROOT}/data/ts_blood_celltype_means_all.tsv"
    print(f"Loading expression data from {expr_file}...")

    # Check if column exists
    with open(expr_file) as f:
        header = f.readline().strip().split("\t")

    ct_col_base = sanitize_ct_name(cell_type_name)
    ct_mean_col = f"{ct_col_base}_mean"
    ct_detect_col = f"{ct_col_base}_detect"

    if ct_mean_col not in header:
        print(f"ERROR: Cell type '{cell_type_name}' not found in expression data")
        print(f"Available columns: {[h for h in header if '_mean' in h]}")
        return None

    print(f"Using columns: {ct_mean_col}, {ct_detect_col}")

    # Load expression data
    ensembl2sym = {}
    sym_data = {}

    with open(expr_file) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sym = row["symbol"]
            ensembl2sym[row["ensembl"]] = sym
            sym_data[sym] = (
                float(row[ct_mean_col]),
                float(row[ct_detect_col]),
            )

    print(f"Loaded expression for {len(sym_data)} genes")

    # Load Reactome pathway membership
    print(f"Loading Reactome pathways...")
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

    # Compute per-compartment pathway values
    DETECT_THRESH = 0.10
    all_data = {}

    for k, _ in COMPARTMENTS:
        print(f"  Computing {k}...")
        results = []

        for pid, rec in pdata[k].items():
            expr_genes = list(rec["expr"])
            if not expr_genes: continue

            n_total = len(rec["all"]); n_expr = len(expr_genes)
            mean_val = sum(sym_data[g][0] for g in expr_genes)
            detect_val = sum(1 for g in expr_genes if sym_data[g][1] > DETECT_THRESH) / n_expr

            results.append({
                "id": pid,
                "name": rec["name"],
                "url": rec["url"],
                "value": round(mean_val, 3),
                "detect": round(detect_val, 4),
                "n_genes": n_expr,
            })

        results.sort(key=lambda x: -x["value"])
        all_data[k] = results
        print(f"    {len(results)} pathways")

    return all_data

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 compute_reactome_for_celltype.py <cell_type_name>")
        print("Examples:")
        print("  python3 compute_reactome_for_celltype.py neutrophil")
        print("  python3 compute_reactome_for_celltype.py 'classical monocyte'")
        sys.exit(1)

    cell_type = " ".join(sys.argv[1:])

    result = compute_for_celltype(cell_type)
    if result:
        print(json.dumps(result, indent=2))
