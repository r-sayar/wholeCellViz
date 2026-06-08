"""Probe the real MitoCarta pathway tree: is it a clean hierarchy we can nest,
or do leaves overlap in ways nesting can't express?"""
import csv
from collections import defaultdict

gene2entries = defaultdict(list)   # sym -> list of full path strings
leaf2genes   = defaultdict(set)
node_children = defaultdict(set)   # parent path -> child path (by prefix)
depth_count   = defaultdict(int)

with open('data/mitocarta3.tsv') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        sym = row['Symbol'].strip()
        raw = (row['MitoPathways'] or '').strip()
        if not raw or raw in ('0', '0.0'):
            continue
        for entry in raw.split('|'):
            parts = [p.strip() for p in entry.split('>')]
            gene2entries[sym].append(parts)
            leaf2genes[parts[-1]].add(sym)
            depth_count[len(parts)] += 1
            for i in range(1, len(parts)):
                node_children[' > '.join(parts[:i])].add(' > '.join(parts[:i+1]))

print("Path depth distribution (how many '>' levels each annotation has):")
for d in sorted(depth_count):
    print(f"  depth {d}: {depth_count[d]} annotations")

# Is "OXPHOS subunits" a parent of, or a sibling-overlap with, the complex leaves?
print("\n--- OXPHOS branch structure ---")
for node in sorted(node_children):
    if node.startswith('OXPHOS'):
        for c in sorted(node_children[node]):
            print(f"  {node}  ->  {c}")

def g(leaf): return leaf2genes[leaf]
ox  = g('OXPHOS subunits')
ci  = g('CI subunits'); ciii = g('CIII subunits'); civ = g('CIV subunits'); cv = g('CV subunits'); cii = g('CII subunits')
union_complexes = ci|ciii|civ|cv|cii
print(f"\n'OXPHOS subunits' leaf: {len(ox)} genes")
print(f"Union of CI/CII/CIII/CIV/CV subunit leaves: {len(union_complexes)} genes")
print(f"  overlap(OXPHOS subunits ∩ complexes): {len(ox & union_complexes)}")
print(f"  in 'OXPHOS subunits' but NOT in any complex leaf: {len(ox - union_complexes)}")
print(f"  in a complex leaf but NOT in 'OXPHOS subunits': {len(union_complexes - ox)}")

# Cross-branch overlap: do leaves under DIFFERENT top roots share genes?
print("\n--- Cross-root overlap (nesting can't express this) ---")
root_of = defaultdict(set)  # gene -> set of top roots
for sym, entries in gene2entries.items():
    for parts in entries:
        root_of[sym].add(parts[0])
multi_root = {s: r for s, r in root_of.items() if len(r) > 1}
print(f"Genes appearing under >1 top-level root: {len(multi_root)} / {len(root_of)} "
      f"({100*len(multi_root)/len(root_of):.0f}%)")
# example
for s in list(multi_root)[:5]:
    print(f"  {s}: {sorted(root_of[s])}")
