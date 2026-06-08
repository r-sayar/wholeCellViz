#!/usr/bin/env python3
"""
Reactome <-> MitoCarta category crosswalk from REAL gene-set overlap.

Both databases are mapped at the gene level on the SAME universe (Tabula
Sapiens-measured mitochondrial genes that have an Entrez id and a MitoCarta
record). For every (Reactome top-group x MitoCarta level-2 category) pair we
compute the shared-gene overlap, so you can see which categories correspond
across databases -- and that the correspondence is many-to-many, not 1:1.

Metrics per pair:
  inter   = |A intersect B|
  jaccard = |A n B| / |A u B|
  overlap = |A n B| / min(|A|,|B|)      (containment)

Output: results/database_crosswalk.html  (self-contained heatmap).
"""
import csv, json, os
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT  = os.path.join(ROOT, "results", "database_crosswalk.html")

# ---- symbol -> entrez ----
with open(os.path.join(DATA, "sym2entrez.json")) as fh:
    sym2entrez = json.load(fh)
sym2entrez = {k: str(v) for k, v in sym2entrez.items()}

# ---- universe: TS-measured mito genes ----
ts_genes = set()
with open(os.path.join(DATA, "tabula_sapiens_mito_expr.tsv")) as fh:
    rdr = csv.reader(fh, delimiter="\t")
    next(rdr)
    for row in rdr:
        if row and row[0]:
            ts_genes.add(row[0])

# ---- MitoCarta: gene -> level-2 categories (and which genes are in mitocarta) ----
mito_cat = defaultdict(set)        # "OXPHOS > Complex I" -> {genes}
mitocarta_genes = set()
with open(os.path.join(DATA, "mitocarta3.tsv")) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        g = row["Symbol"]
        mitocarta_genes.add(g)
        raw = row.get("MitoPathways", "") or ""
        if raw in ("", "0", "0.0"):
            continue
        for chunk in raw.split("|"):
            parts = [p.strip() for p in chunk.split(">") if p.strip()]
            if len(parts) >= 2:
                mito_cat[f"{parts[0]} > {parts[1]}"].add(g)

# Universe = TS ∩ MitoCarta ∩ has-entrez
universe = {g for g in (ts_genes & mitocarta_genes) if g in sym2entrez}
entrez2sym = {sym2entrez[g]: g for g in universe}
universe_entrez = set(entrez2sym)

# restrict MitoCarta category gene sets to the universe
mito_sets = {c: (gs & universe) for c, gs in mito_cat.items()}
mito_sets = {c: gs for c, gs in mito_sets.items() if len(gs) >= 3}

# ---- Reactome: top-group id -> name  (from mito_groups) ----
group_name = {}
with open(os.path.join(DATA, "reactome_mito_groups.tsv")) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        group_name[row["group_id"]] = row["group_name"]
group_ids = set(group_name)

# ---- Reactome gene sets: stream the All-Levels file, HSA + our group ids only ----
react_sets = defaultdict(set)      # group_name -> {genes}
with open(os.path.join(DATA, "reactome_gene2pathway.txt")) as fh:
    for line in fh:
        # entrez \t pathway_id \t url \t name \t evidence \t species
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[5] != "Homo sapiens":
            continue
        pid, ent = f[1], f[0]
        if pid in group_ids and ent in universe_entrez:
            react_sets[group_name[pid]].add(entrez2sym[ent])

react_sets = {g: s for g, s in react_sets.items() if len(s) >= 3}

# ---- overlap matrix ----
react_rows = sorted(react_sets, key=lambda r: -len(react_sets[r]))
# order MitoCarta cols by level-1 branch then size, for visual grouping
mito_cols = sorted(mito_sets, key=lambda c: (c.split(" > ")[0], -len(mito_sets[c])))

cells = []
for r in react_rows:
    A = react_sets[r]
    for c in mito_cols:
        B = mito_sets[c]
        inter = len(A & B)
        if inter == 0:
            continue
        union = len(A | B)
        cells.append({
            "r": react_rows.index(r), "c": mito_cols.index(c),
            "n": inter,
            "j": round(inter / union, 3),
            "o": round(inter / min(len(A), len(B)), 3),
            "g": sorted(A & B)[:40],
        })

payload = {
    "universe": len(universe),
    "react_rows": [{"name": r, "n": len(react_sets[r])} for r in react_rows],
    "mito_cols": [{"name": c, "n": len(mito_sets[c]),
                   "branch": c.split(" > ")[0]} for c in mito_cols],
    "cells": cells,
}

print(f"universe genes: {len(universe)}")
print(f"Reactome groups (>=3 genes): {len(react_rows)}")
print(f"MitoCarta level-2 cats (>=3 genes): {len(mito_cols)}")
print(f"non-zero overlap cells: {len(cells)}")
# quick sanity: top overlaps
top = sorted(cells, key=lambda x: -x["o"])[:8]
for t in top:
    print(f"  o={t['o']:.2f} j={t['j']:.2f} n={t['n']:3d}  "
          f"{react_rows[t['r']]}  X  {mito_cols[t['c']]}")

# ---- render ----
from build_crosswalk_template import TEMPLATE
html = TEMPLATE.replace("/*__DATA__*/", json.dumps(payload, separators=(",", ":")))
with open(OUT, "w") as fh:
    fh.write(html)
print("wrote", OUT, f"({os.path.getsize(OUT)//1024} KB)")
