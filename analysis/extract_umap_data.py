"""
Extract real UMAP coordinates + mito expression from ts_blood.h5ad for Level 5 viz.
Outputs: data/umap_cells.json  (subsampled ~8k cells, stratified by cell type)
"""
import h5py
import numpy as np
import scipy.sparse as sp
import json, random, sys

random.seed(42)
np.random.seed(42)

H5_PATH  = "data/ts_blood.h5ad"
MITO_PATH = "data/mitocarta3.tsv"
OUT_PATH  = "data/umap_cells.json"
MAX_CELLS = 8000   # total cells to emit

print("Loading h5ad...", flush=True)
f = h5py.File(H5_PATH, "r")

# ── UMAP coords (50115 × 2) ──────────────────────────────────────────────────
umap_xy = f["obsm/X_umap"][:]                       # float32

# ── Cell type labels ─────────────────────────────────────────────────────────
ct_cats  = f["obs/cell_type/categories"][:].astype(str)
ct_codes = f["obs/cell_type/codes"][:]
cell_types = ct_cats[ct_codes]                       # array of strings

# ── Gene names (for mito matching) ───────────────────────────────────────────
gene_ids   = f["var/_index"][:].astype(str)
gname_cats = f["var/feature_name/categories"][:].astype(str)
gname_codes= f["var/feature_name/codes"][:]
gene_names = gname_cats[gname_codes]

# ── MitoCarta gene set ───────────────────────────────────────────────────────
mito_genes = set()
with open(MITO_PATH) as fh:
    hdr = fh.readline().strip().split("\t")
    sym_col = hdr.index("Symbol")
    for line in fh:
        parts = line.strip().split("\t")
        if parts: mito_genes.add(parts[sym_col])

mito_idx = np.array([i for i, g in enumerate(gene_names) if g in mito_genes])
print(f"Mito genes matched: {len(mito_idx)}", flush=True)

# ── Load sparse matrix ───────────────────────────────────────────────────────
print("Loading expression matrix (sparse)...", flush=True)
data    = f["X/data"][:]
indices = f["X/indices"][:]
indptr  = f["X/indptr"][:]
n_cells = len(indptr) - 1
n_genes = len(gene_ids)
X = sp.csr_matrix((data, indices, indptr), shape=(n_cells, n_genes))
f.close()
print(f"Matrix loaded: {n_cells} cells × {n_genes} genes", flush=True)

# ── Mito expression per cell (sum over mito genes, log1p-normalised later) ──
print("Computing per-cell mito expression...", flush=True)
mito_counts = np.array(X[:, mito_idx].sum(axis=1)).flatten()  # (n_cells,)
total_counts = np.array(X.sum(axis=1)).flatten()
# fraction of counts from mito genes
mito_frac = np.where(total_counts > 0, mito_counts / total_counts, 0.0)

# ── Stratified subsample ─────────────────────────────────────────────────────
uniq_ct, ct_inv, ct_cnts = np.unique(cell_types, return_inverse=True, return_counts=True)
n_ct = len(uniq_ct)
target_per_ct = max(1, MAX_CELLS // n_ct)

keep_idx = []
for c in range(n_ct):
    cell_idx = np.where(ct_inv == c)[0]
    n_keep = min(len(cell_idx), target_per_ct)
    chosen = np.random.choice(cell_idx, n_keep, replace=False)
    keep_idx.append(chosen)
keep_idx = np.concatenate(keep_idx)

# Trim to MAX_CELLS if we went over
if len(keep_idx) > MAX_CELLS:
    keep_idx = np.random.choice(keep_idx, MAX_CELLS, replace=False)

print(f"Subsampled {len(keep_idx)} cells across {n_ct} types", flush=True)

# ── Build output JSON ─────────────────────────────────────────────────────────
# mito_frac → 0–1; normalise to 0–1 range for colour encoding
frac_sub = mito_frac[keep_idx]
fmin, fmax = frac_sub.min(), frac_sub.max()
frac_norm = ((frac_sub - fmin) / (fmax - fmin)).tolist()

cells = []
for i, idx in enumerate(keep_idx):
    x, y = float(umap_xy[idx, 0]), float(umap_xy[idx, 1])
    cells.append({
        "x": round(x, 3),
        "y": round(y, 3),
        "ct": cell_types[idx],
        "mf": round(frac_norm[i], 4),  # normalised mito fraction
    })

# Summary stats per cell type (for centroids / labels)
ct_summary = {}
for c, ct_name in enumerate(uniq_ct):
    mask = ct_inv == c
    ct_summary[ct_name] = {
        "n": int(ct_cnts[c]),
        "cx": round(float(umap_xy[mask, 0].mean()), 3),
        "cy": round(float(umap_xy[mask, 1].mean()), 3),
        "mf_mean": round(float(mito_frac[mask].mean()), 4),
    }

out = {
    "cells": cells,
    "ct_summary": ct_summary,
    "mf_range": [round(float(fmin), 6), round(float(fmax), 6)],
    "n_total": int(n_cells),
}

with open(OUT_PATH, "w") as fh:
    json.dump(out, fh, separators=(",", ":"))

print(f"Written {OUT_PATH} ({len(cells)} cells, {n_ct} cell types)", flush=True)
