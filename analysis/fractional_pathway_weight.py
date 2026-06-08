"""
Compare current (full-count) vs fractional (1/k) pathway RNA attribution for
Level 3 (MitoCarta leaf pathways). A gene in k leaf pathways contributes
RNA/k to each, so total RNA is conserved across tiles instead of inflated.
"""
import csv
from collections import defaultdict

# ── per-gene RNA counts (Tabula Sapiens blood) ─────────────────
rna = {}  # sym -> {cell: count}
with open('data/tabula_sapiens_mito_expr.tsv') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        rna[row['Symbol'].strip()] = {
            'neutrophil': float(row['neutrophil']),
            'monocyte':   float(row['monocyte']),
        }

# ── gene -> set of leaf MitoCarta pathways ─────────────────────
gene2leaves = defaultdict(set)
leaf2genes  = defaultdict(set)
with open('data/mitocarta3.tsv') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        sym = row['Symbol'].strip()
        raw = (row['MitoPathways'] or '').strip()
        if not raw or raw in ('0', '0.0'):
            continue
        for entry in raw.split('|'):
            leaf = entry.split('>')[-1].strip()
            if leaf:
                gene2leaves[sym].add(leaf)
                leaf2genes[leaf].add(sym)

k = {g: len(p) for g, p in gene2leaves.items()}  # pathways per gene

def pathway_totals(cell):
    full = defaultdict(float)
    frac = defaultdict(float)
    for leaf, genes in leaf2genes.items():
        for g in genes:
            if g not in rna:
                continue
            v = rna[g][cell]
            full[leaf] += v
            frac[leaf] += v / k[g]
    return full, frac

for cell in ('monocyte', 'neutrophil'):
    full, frac = pathway_totals(cell)
    grand_full = sum(full.values())
    grand_frac = sum(frac.values())
    print(f"\n{'='*78}\n{cell.upper()}")
    print(f"  Σ over tiles  full-count = {grand_full:8.1f}   fractional = {grand_frac:8.1f}")
    print(f"  (fractional Σ == total RNA of annotated genes; full-count inflates {grand_full/grand_frac:.2f}×)")
    # rank by full, show shrink factor under fractional
    rows = []
    for leaf in full:
        f0, f1 = full[leaf], frac[leaf]
        rows.append((f0, f1, f1/f0 if f0 else 0, leaf))
    rows.sort(reverse=True)
    print(f"\n  {'pathway':<32}{'full':>9}{'frac':>9}{'keep%':>7}  rank Δ")
    rank_full = {leaf: i for i, (_, _, _, leaf) in enumerate(sorted(rows, key=lambda x:-x[0]))}
    rank_frac = {leaf: i for i, leaf in enumerate(
        [r[3] for r in sorted(rows, key=lambda x:-x[1])])}
    for f0, f1, keep, leaf in rows[:22]:
        d = rank_full[leaf] - rank_frac[leaf]
        arrow = f"{'+' if d>0 else ''}{d}" if d else "·"
        print(f"  {leaf:<32}{f0:9.1f}{f1:9.1f}{100*keep:6.0f}%  {arrow:>5}")
    # biggest losers (most promiscuous genes)
    print(f"\n  Most-deflated pathways (lowest keep%, min full 2.0):")
    for f0, f1, keep, leaf in sorted([r for r in rows if r[0] >= 2.0], key=lambda x:x[2])[:8]:
        print(f"    {leaf:<32}{100*keep:5.0f}%   {f0:7.1f} -> {f1:6.1f}")
