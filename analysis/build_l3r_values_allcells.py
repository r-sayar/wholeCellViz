#!/usr/bin/env python3
"""
Generate L3R_VALUES_ALL — per-cell-type flat/honest RNA sums for the mito Reactome
subgroups (the L3½ bars). Mirrors build_reactome_honest.py's gene-membership logic
exactly (mito genes in each subgroup's ROOT pathway), but computes the Σ-RNA for ALL
25 Tabula Sapiens cell types instead of just neutrophil/monocyte.

Output: results/l3r_values_all.js
  const L3R_VALUES_ALL = {
    flat:   { "<exact cell type name>": { "<subgroupId>": value, ... }, ... },
    honest: { "<exact cell type name>": { "<subgroupId>": value, ... }, ... }
  };

applyMode() in the HTML picks L3R_VALUES_ALL[mode][selectedCTName][subgroupId] to drive
the displayed (mono) bar column. Keyed by EXACT UMAP_DATA.ct name — no sanitization.
"""
import csv, json
from collections import defaultdict

ROOT = "/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization"

# ── subgroup roots (reactome_id == subgroup_id), same as build_reactome_honest.py ──
roots = {}
with open(f"{ROOT}/data/reactome_mito_groups.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["reactome_id"] == row["subgroup_id"]:
            roots[row["subgroup_id"]] = row["subgroup_name"]
print(f"Subgroup roots: {len(roots)}")

# ── symbol/entrez maps ─────────────────────────────────────────
sym2entrez = json.load(open(f"{ROOT}/data/sym2entrez.json"))
entrez2sym = {str(e): s for s, e in sym2entrez.items()}

# ── per-cell-type expression by symbol (all 25 cell types) ─────
# Header pairs: <ct>_mean / <ct>_detect. Recover exact cell type names by reversing
# the sanitization used in extract_reactome_genes_only.py? No — we instead map the
# sanitized column back to the exact UMAP name via a fixed list.
UMAP_CT = ["CD141-positive myeloid dendritic cell","CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta memory T cell","CD8-positive, alpha-beta T cell",
    "CD8-positive, alpha-beta cytokine secreting effector T cell","T cell","basophil",
    "classical monocyte","common myeloid progenitor","erythrocyte","granulocyte",
    "hematopoietic stem cell","macrophage","mature NK T cell","memory B cell","monocyte",
    "naive B cell","naive thymus-derived CD4-positive, alpha-beta T cell","neutrophil",
    "non-classical monocyte","plasma cell","plasmablast","plasmacytoid dendritic cell",
    "platelet","type I NK T cell"]

def sanitize(ct):
    return ct.lower().replace(", ", "_").replace(" ", "_").replace("-", "")

san2ct = {sanitize(ct): ct for ct in UMAP_CT}

# Read expression: symbol -> {exact_ct_name: mean}
expr = {}            # sym -> {ct: mean}
with open(f"{ROOT}/data/reactome_genes_celltype_means.tsv") as f:
    reader = csv.DictReader(f, delimiter="\t")
    mean_cols = [c for c in reader.fieldnames if c.endswith("_mean")]
    # map each *_mean column to exact ct name
    col2ct = {}
    for c in mean_cols:
        san = c[:-5]
        if san in san2ct:
            col2ct[c] = san2ct[san]
    missing = set(san2ct) - {c[:-5] for c in col2ct}
    if missing:
        print("WARNING unmatched sanitized cols:", missing)
    for row in reader:
        sym = row["symbol"]
        expr[sym] = {col2ct[c]: float(row[c]) for c in col2ct}
print(f"Expression genes: {len(expr)}; cell types: {len(set().union(*[d.keys() for d in list(expr.values())[:1]])) if expr else 0}")

# ── mito genes in each subgroup's root pathway (mirror original) ──
# Original constrained to genes present in tabula_sapiens_mito_expr.tsv (mito set).
mito_syms = set()
with open(f"{ROOT}/data/tabula_sapiens_mito_expr.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        mito_syms.add(row["Symbol"].strip())
print(f"Mito gene universe (TS-measured): {len(mito_syms)}")

pid_syms = defaultdict(set)
with open(f"{ROOT}/data/reactome_gene2pathway.txt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 6 or p[5] != "Homo sapiens":
            continue
        if p[1] in roots:
            sym = entrez2sym.get(p[0])
            if sym and sym in mito_syms:
                pid_syms[p[1]].add(sym)
print(f"Subgroups with genes: {len(pid_syms)}")

# ── 1/k weighting (over mito subgroups) ────────────────────────
k = defaultdict(int)
for sg, gs in pid_syms.items():
    for g in gs:
        k[g] += 1

# ── compute flat/honest per cell type ──────────────────────────
CELLS = UMAP_CT

def ev(sym, ct):
    d = expr.get(sym)
    return d.get(ct, 0.0) if d else 0.0

flat = {ct: {} for ct in CELLS}
honest = {ct: {} for ct in CELLS}
for sg, gs in pid_syms.items():
    for ct in CELLS:
        sf = sum(ev(g, ct) for g in gs)
        sh = sum(ev(g, ct) / k[g] for g in gs if k[g] > 0)
        flat[ct][sg] = round(sf, 2)
        honest[ct][sg] = round(sh, 2)

# coverage report: how many subgroup genes are missing from expr
missing_genes = set()
for gs in pid_syms.values():
    for g in gs:
        if g not in expr:
            missing_genes.add(g)
print(f"Subgroup genes missing from expr table: {len(missing_genes)} "
      f"(of {len(k)} unique) → contribute 0")

# ── emit ───────────────────────────────────────────────────────
L3R_VALUES_ALL = {"flat": flat, "honest": honest}
out = f"{ROOT}/results/l3r_values_all.js"
with open(out, "w") as f:
    f.write("const L3R_VALUES_ALL = " + json.dumps(L3R_VALUES_ALL, separators=(",", ":")) + ";\n")

import os
print(f"\n✓ Wrote {out} ({os.path.getsize(out)//1024} KB)")
print(f"  Cell types: {len(CELLS)}, Subgroups: {len(pid_syms)}")
# sanity: print a couple values for neutrophil/classical monocyte vs a new type
for sg in list(pid_syms)[:1]:
    print(f"  e.g. {sg} ({roots[sg]}):")
    for ct in ("neutrophil", "classical monocyte", "macrophage", "erythrocyte"):
        print(f"     {ct:20s} flat={flat[ct][sg]:8.2f} honest={honest[ct][sg]:8.2f}")
