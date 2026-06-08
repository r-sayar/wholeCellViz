#!/usr/bin/env python3
"""
Fast VECTORIZED extraction: expression means for genes in Reactome pathways.

Key optimization: subset the matrix to Reactome gene columns ONCE, then compute
per-cell-type means/detection with vectorized numpy ops over rows (25 cell types),
instead of slow per-gene CSR column slicing (which was 2000x25 slow slices).

Output: data/reactome_genes_celltype_means.tsv (~2k genes x 25 cell types)
"""
import anndata
import numpy as np
import scipy.sparse as sp
import csv

ROOT = "/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization"

print("Step 1: Load AnnData...")
adata = anndata.read_h5ad(f"{ROOT}/data/ts_blood.h5ad")
print(f"  Shape: {adata.shape} (cells x genes)")

# Raw matrix + var
X = adata.raw.X if adata.raw is not None else adata.X
var_df = adata.raw.var if adata.raw is not None else adata.var
gene_names = list(var_df.index)            # ensembl IDs
gene_to_idx = {g: i for i, g in enumerate(gene_names)}
try:
    ensembl_to_feature = dict(zip(gene_names, var_df["feature_name"].tolist()))
except Exception:
    ensembl_to_feature = {g: g for g in gene_names}

# Cell types
cell_types = sorted(adata.obs["cell_type"].unique())
print(f"  Cell types: {len(cell_types)}")

# Step 2: Reactome gene set
print("\nStep 2: Find Reactome genes...")
reactome_genes = set()
with open(f"{ROOT}/data/Ensembl2Reactome_All_Levels.txt") as f:
    for line in f:
        ens = line.split("\t", 1)[0]
        if ens in gene_to_idx:
            reactome_genes.add(ens)
reactome_genes = sorted(reactome_genes)
gene_idx = np.array([gene_to_idx[g] for g in reactome_genes])
print(f"  {len(reactome_genes)} Reactome genes found")

# Step 3: Subset matrix to Reactome gene COLUMNS once (CSC is fast for column subsetting)
print("\nStep 3: Subset matrix to Reactome columns...")
X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
X_sub = X[:, gene_idx].tocsr()          # (cells x n_reactome_genes), dense-ish small
X_sub_dense = np.asarray(X_sub.todense(), dtype=np.float32)   # 50k x 2k = ~400MB, fine
print(f"  Subset shape: {X_sub_dense.shape}")

# Step 4: Vectorized per-cell-type means + detection
print("\nStep 4: Compute per-cell-type stats (vectorized)...")
ct_means = {}     # ct -> array of len n_genes
ct_detect = {}
for ct in cell_types:
    mask = (adata.obs["cell_type"] == ct).values
    block = X_sub_dense[mask, :]          # (n_cells_in_ct x n_genes)
    ct_means[ct] = block.mean(axis=0)
    ct_detect[ct] = (block > 0).mean(axis=0)
    print(f"  {ct:45s} ({mask.sum():,} cells)")

# Step 5: Write TSV
print("\nStep 5: Write output...")
output_path = f"{ROOT}/data/reactome_genes_celltype_means.tsv"

def ct_col(ct):
    return ct.lower().replace(", ", "_").replace(" ", "_").replace("-", "")

header = ["ensembl", "symbol"]
for ct in cell_types:
    header += [f"{ct_col(ct)}_mean", f"{ct_col(ct)}_detect"]

with open(output_path, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(header)
    for gi, ens in enumerate(reactome_genes):
        row = [ens, ensembl_to_feature.get(ens, ens)]
        for ct in cell_types:
            row.append(round(float(ct_means[ct][gi]), 6))
            row.append(round(float(ct_detect[ct][gi]), 6))
        w.writerow(row)

print(f"\n✓ Done: {output_path}")
print(f"  Genes: {len(reactome_genes)}, Cell types: {len(cell_types)}, Columns: {len(header)}")
