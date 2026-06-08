"""
QA: verify the honest-toggle build is internally consistent across all three
affected levels (L3 MitoCarta, L3½ Reactome, L4 GO CC).
Run from the project root. Should print only PASS lines.
"""
import json, re, csv, sys, math
from collections import defaultdict

HTML = 'results/transcriptome_multilevel_viz.html'
CELLS = ('neutrophil', 'monocyte')
TOL = 0.02   # 2% tolerance for conservation checks

html = open(HTML).read()
errors = []

def check(cond, msg):
    if cond:
        print(f"PASS  {msg}")
    else:
        errors.append(msg)
        print(f"FAIL  {msg}")

# ── helpers ────────────────────────────────────────────────────
def find_json(anchor):
    """Find and parse the JSON object/array that immediately follows `anchor` in html."""
    idx = html.index(anchor)
    start = html.index(anchor) + len(anchor)
    # skip whitespace
    while start < len(html) and html[start] in ' \t\n\r':
        start += 1
    opener = html[start]
    closer = '}' if opener == '{' else ']'
    depth, i = 0, start
    while i < len(html):
        ch = html[i]
        if ch == opener:   depth += 1
        elif ch == closer: depth -= 1
        if depth == 0:
            return json.loads(html[start:i+1])
        i += 1
    raise ValueError(f"unmatched braces after anchor: {anchor[:60]}")

rna_mito = {}
with open('data/tabula_sapiens_mito_expr.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        rna_mito[r['Symbol'].strip()] = {c: float(r[c]) for c in CELLS}

sym2entrez = json.load(open('data/sym2entrez.json'))
entrez2sym = {str(e): s for s, e in sym2entrez.items()}

# ────────────────────────────────────────────────────────────────
# L3 MitoCarta (Levels 3) — MITO_NESTED / MITO_FLAT
# ────────────────────────────────────────────────────────────────
print("\n── Level 3 (MitoCarta) ──")
MITO_NESTED = find_json('const MITO_NESTED = ')
MITO_FLAT   = find_json('const MITO_FLAT = ')

def leaf_sum(tree, cell):
    s = 0.0
    def walk(n):
        nonlocal s
        if 'val' in n: s += n['val'][cell]
        for c in n.get('children', []): walk(c)
    walk(tree)
    return s

tot_mito_neut = sum(v['neutrophil'] for v in rna_mito.values())
tot_mito_mono = sum(v['monocyte']   for v in rna_mito.values())

nested_neut = leaf_sum(MITO_NESTED, 'neutrophil')
nested_mono = leaf_sum(MITO_NESTED, 'monocyte')
flat_neut   = leaf_sum(MITO_FLAT, 'neutrophil')
flat_mono   = leaf_sum(MITO_FLAT, 'monocyte')

check(abs(nested_mono / tot_mito_mono - 1) < TOL,
      f"MITO_NESTED conserves mono  ({nested_mono:.1f} / {tot_mito_mono:.1f} = {nested_mono/tot_mito_mono:.4f})")
check(flat_mono / nested_mono > 1.5,
      f"MITO_FLAT inflates >1.5×  ({flat_mono/nested_mono:.2f}×)")
check(MITO_NESTED.get('name') == MITO_FLAT.get('name'),
      "MITO_NESTED and MITO_FLAT share same tree skeleton")

# ────────────────────────────────────────────────────────────────
# L3½ Reactome — L3R_VALUES
# ────────────────────────────────────────────────────────────────
print("\n── Level 3½ (Reactome) ──")
L3R_VALUES = find_json('const L3R_VALUES = ')

flat_sum  = sum(v['mono'] for v in L3R_VALUES['flat'].values())
honest_sum = sum(v['mono'] for v in L3R_VALUES['honest'].values())

# recompute total RNA from gene2pathway
roots = {}
with open('data/reactome_mito_groups.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['reactome_id'] == r['subgroup_id']:
            roots[r['subgroup_id']] = r['subgroup_name']
pid_syms = defaultdict(set)
with open('data/reactome_gene2pathway.txt') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) < 6 or p[5] != 'Homo sapiens': continue
        if p[1] in roots:
            sym = entrez2sym.get(p[0])
            if sym and sym in rna_mito: pid_syms[p[1]].add(sym)
tot_reactome_mono = sum(rna_mito[g]['monocyte'] for sg in pid_syms.values() for g in sg
                        if g in rna_mito) / len(pid_syms) * len(pid_syms)
tot_reactome_mono = sum(rna_mito[g]['monocyte']
                        for g in {g for gs in pid_syms.values() for g in gs} if g in rna_mito)

check(abs(honest_sum / tot_reactome_mono - 1) < TOL,
      f"L3R honest conserves mono  ({honest_sum:.1f} / {tot_reactome_mono:.1f} = {honest_sum/tot_reactome_mono:.4f})")
check(flat_sum / honest_sum > 4,
      f"L3R flat inflates >4×  ({flat_sum/honest_sum:.2f}×)")
check(len(L3R_VALUES['flat']) == 126,
      f"L3R_VALUES covers 126 subgroups  (got {len(L3R_VALUES['flat'])})")

# spot-checks
SPOTS = {
    'R-HSA-1428517': {'name':'Aerobic respiration', 'flat_min':1500, 'honest_max':500},
    'R-HSA-9612973': {'name':'Autophagy',           'flat_min':10,   'honest_max':50},
}
for pid, s in SPOTS.items():
    f = L3R_VALUES['flat'].get(pid, {}).get('mono', 0)
    h = L3R_VALUES['honest'].get(pid, {}).get('mono', 0)
    check(f >= s['flat_min'], f"  {s['name']} flat mono={f:.1f} >= {s['flat_min']}")
    check(h <= s['honest_max'], f"  {s['name']} honest mono={h:.1f} <= {s['honest_max']}")
    check(h < f, f"  {s['name']} honest < flat")

# applyMode + vizRegister present
check('applyMode()' in html, "applyMode() call present in IIFE")
check(html.count('vizRegister(renderAll)') == 1, "renderAll registered once")

# ────────────────────────────────────────────────────────────────
# L4 GO CC — L4_VALUES
# ────────────────────────────────────────────────────────────────
print("\n── Level 4 (GO CC) ──")
L4_VALUES = find_json('const L4_VALUES = ')

flat4  = {k: v['n'] for k, v in L4_VALUES['flat'].items()}
honest4= {k: v['n'] for k, v in L4_VALUES['honest'].items()}

flat4_sum   = sum(flat4.values())
honest4_sum = sum(honest4.values())

check(len(flat4) == 9, f"L4_VALUES covers 9 CC terms  (got {len(flat4)})")
check(flat4_sum > honest4_sum, f"L4 flat > honest  ({flat4_sum:.1f} > {honest4_sum:.1f})")
MITO_ID = 'GO:0005739'
check(flat4[MITO_ID]   == max(flat4.values()),   f"Mitochondrion is biggest tile in flat")
check(honest4[MITO_ID] == max(honest4.values()), f"Mitochondrion is biggest tile in honest")
check(honest4[MITO_ID] / flat4[MITO_ID] > honest4_sum / flat4_sum,
      "Mitochondrion gains share in honest (less sharing than other compartments)")
check(html.count('vizRegister(drawCell)') == 1, "drawCell registered once")

# ────────────────────────────────────────────────────────────────
# Global scaffold
# ────────────────────────────────────────────────────────────────
print("\n── Global scaffold ──")
check("window.VIZ_MODE = 'nested'" in html,       "VIZ_MODE default = nested")
check("window.vizRegister" in html,               "vizRegister defined")
check("window.vizSetMode"  in html,               "vizSetMode defined")
check("window.VIZ_REDRAW"  in html,               "VIZ_REDRAW bus present")

# ────────────────────────────────────────────────────────────────
print(f"\n{'='*50}")
if errors:
    print(f"FAILED: {len(errors)} checks")
    for e in errors: print(f"  - {e}")
    sys.exit(1)
else:
    print("All checks passed.")
