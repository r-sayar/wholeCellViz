"""
Build the MitoCarta trees for Level 3, using the shared nested_lib so the same
counted-once logic is reused across all treemap levels:
  (1) roll-up dedup  — a gene's claim on a shallow catch-all leaf (e.g.
      'OXPHOS > OXPHOS subunits') is dropped when a deeper sibling leaf in the
      same root (e.g. 'OXPHOS > Complex I > CI subunits') also claims it.
  (2) 1/k splitting  — after dedup, a gene in k distinct leaves donates RNA/k to
      each, so the tree conserves total RNA (no double-count).

Outputs (same tree skeleton, two value sets):
  - results/mito_nested.json  honest (dedup + 1/k)  -> embedded as MITO_NESTED
  - results/mito_flat.json    flat   (full count)   -> embedded as MITO_FLAT
"""
import csv, json
from collections import defaultdict

import nested_lib as nl

CELLS = ('neutrophil', 'monocyte')

# ── per-gene RNA ───────────────────────────────────────────────
rna = {}
with open('data/tabula_sapiens_mito_expr.tsv') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        rna[row['Symbol'].strip()] = {c: float(row[c]) for c in CELLS}

# ── gene -> list of full path tuples ───────────────────────────
gene_paths = defaultdict(list)
with open('data/mitocarta3.tsv') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        sym = row['Symbol'].strip()
        raw = (row['MitoPathways'] or '').strip()
        if not raw or raw in ('0', '0.0'):
            continue
        for entry in raw.split('|'):
            parts = tuple(p.strip() for p in entry.split('>') if p.strip())
            if parts:
                gene_paths[sym].append(parts)

# ── honest build (dedup + 1/k) ─────────────────────────────────
leaf_honest, gene_leaves, k = nl.leaf_values_honest(gene_paths, rna, CELLS, dedup=True)
ref = nl.total_rna(gene_paths, rna, CELLS)
ratios = nl.assert_conservation(leaf_honest, ref, CELLS, tol=1e-6, label="MitoCarta")
print("Conservation (honest Σleaves / total RNA):")
for c in CELLS:
    print(f"  {c:11s} ratio={ratios[c]:.6f}")
multi = sum(1 for g in k if k[g] > 1)
print(f"Genes split across >1 leaf (after dedup): {multi}/{len(k)} "
      f"({100*multi/len(k):.0f}%)   mean k={sum(k.values())/len(k):.2f}")

# ── flat build (full count, same leaf-path skeleton) ───────────
leaf_flat = nl.leaf_values_flat(gene_paths, rna, CELLS)
flat_ratio = nl.conservation_ratios(leaf_flat, ref, CELLS)
print("\nInflation (flat Σleaves / total RNA) — should be >1, the double-count:")
for c in CELLS:
    print(f"  {c:11s} ratio={flat_ratio[c]:.4f}")

nested = nl.build_tree(leaf_honest, CELLS, 'mito')
flat = nl.remap_tree_values(nested, leaf_flat, CELLS)
with open('results/mito_nested.json', 'w') as f:
    json.dump(nested, f, indent=0)
with open('results/mito_flat.json', 'w') as f:
    json.dump(flat, f, indent=0)
print("\nWrote results/mito_nested.json and results/mito_flat.json")

# ── OXPHOS share: the headline flat-vs-honest finding ──────────
def oxphos_share(tree, cell):
    tot = 0.0; ox = 0.0
    def walk(node, in_ox):
        nonlocal tot, ox
        if 'val' in node:
            tot += node['val'][cell]
            if in_ox:
                ox += node['val'][cell]
        for ch in node.get('children', []):
            walk(ch, in_ox or ch['name'] == 'OXPHOS')
    walk(tree, False)
    return 100 * ox / tot
print("\nOXPHOS share of mito RNA (monocyte):")
print(f"  flat (double-counted): {oxphos_share(flat,'monocyte'):.1f}%")
print(f"  honest (counted once): {oxphos_share(nested,'monocyte'):.1f}%")
