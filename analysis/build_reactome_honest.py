"""
Phase 2: make Level 3½ (Reactome subgroups) quantitatively honest, wired to the
global flat↔counted-once toggle (window.VIZ_MODE), mirroring Level 3.

Subgroup membership = the mito genes (Tabula-Sapiens-measured) in that subgroup's
ROOT Reactome pathway (reactome_id == subgroup_id), pulled from reactome_gene2pathway.
This reproduces the file's per-subgroup gene COUNT (d.ng) exactly.

Two value sets, both in RAW RNA units (like Level 3 — NOT the old TSV-normalised
totals, which used an unrecoverable external normalisation):
  flat[sg]   = Σ rna(g)          full double-count   (Σ over subgroups ≈ 5.6× total)
  honest[sg] = Σ rna(g)/k(g)     k = #subgroups holding g → Σ over subgroups == total RNA

Embeds L3R_VALUES = {flat, honest} and rewires the init so a render re-applies the
current mode. Asserts each HTML replacement matches exactly once (not idempotent).
"""
import csv, json
from collections import defaultdict

F = 'results/transcriptome_multilevel_viz.html'
CELLS = ('neutrophil', 'monocyte')
SHORT = {'neutrophil': 'neut', 'monocyte': 'mono'}

# ── per-gene RNA ───────────────────────────────────────────────
rna = {}
with open('data/tabula_sapiens_mito_expr.tsv') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        rna[row['Symbol'].strip()] = {c: float(row[c]) for c in CELLS}

sym2entrez = json.load(open('data/sym2entrez.json'))
entrez2sym = {str(e): s for s, e in sym2entrez.items()}

# ── subgroup roots (reactome_id == subgroup_id) ────────────────
roots = {}  # subgroup_id -> name
with open('data/reactome_mito_groups.tsv') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        if row['reactome_id'] == row['subgroup_id']:
            roots[row['subgroup_id']] = row['subgroup_name']

# ── mito genes in each subgroup's root pathway ─────────────────
pid_syms = defaultdict(set)
with open('data/reactome_gene2pathway.txt') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) < 6 or p[5] != 'Homo sapiens':
            continue
        if p[1] in roots:
            sym = entrez2sym.get(p[0])
            if sym and sym in rna:
                pid_syms[p[1]].add(sym)

# ── 1/k weighting ──────────────────────────────────────────────
k = defaultdict(int)
for sg, gs in pid_syms.items():
    for g in gs:
        k[g] += 1

flat = {sg: {c: sum(rna[g][c] for g in gs) for c in CELLS} for sg, gs in pid_syms.items()}
honest = {sg: {c: sum(rna[g][c] / k[g] for g in gs) for c in CELLS} for sg, gs in pid_syms.items()}

# ── conservation report ────────────────────────────────────────
tot = {c: sum(rna[g][c] for g in k) for c in CELLS}
for c in CELLS:
    sf = sum(v[c] for v in flat.values())
    sh = sum(v[c] for v in honest.values())
    print(f"{c:11s} total RNA={tot[c]:8.1f}  Σflat={sf:8.1f} ({sf/tot[c]:.3f}×)  Σhonest={sh:8.1f} ({sh/tot[c]:.4f}×)")

# ── emit L3R_VALUES keyed by short cell name, rounded ───────────
def pack(d):
    return {sg: {SHORT[c]: round(v[c], 2) for c in CELLS} for sg, v in d.items()}

L3R_VALUES = {'flat': pack(flat), 'honest': pack(honest)}
vjson = json.dumps(L3R_VALUES, separators=(',', ':'))
print(f"L3R_VALUES: {len(flat)} subgroups, {len(vjson)} bytes")

# ── patch the HTML ─────────────────────────────────────────────
html = open(F).read()

def sub(old, new, label):
    global html
    assert html.count(old) == 1, f"[{label}] expected 1 match, got {html.count(old)}"
    html = html.replace(old, new)
    print("ok:", label)

# 1) replace the one-shot note forEach with L3R_VALUES + applyMode()
old_note = """  SUBGROUPS.forEach(d=>{
    const _t=L3R_TOTAL[d.id], _s=(_t&&_t>0)?Math.round(100*d.ng/_t):null;
    d.note = 'Reactome: '+d.name+'\\n'+d.g+'\\nNeut='+d.neut+' · Mono='+d.mono+' · n='+d.ng+' genes'
      + (_s===null?'':'\\nmito-specificity: '+d.ng+'/'+_t+' = '+_s+'% '+(_s>=50?'(core)':_s>=15?'(partial)':'(shared)'));
  });"""
new_note = """  const L3R_VALUES = """ + vjson + """;
  // honest (1/k counted-once) vs flat (full double-count) RNA per subgroup, in raw
  // Tabula-Sapiens units. Toggled by the global flat↔counted-once switch; mirrors
  // Level 3's MITO_NESTED/MITO_FLAT. applyMode() re-points d.neut/d.mono + rebuilds
  // the tooltip note; renderAll() calls it so a toggle redraw re-applies the mode.
  function applyMode(){
    const honest = window.VIZ_MODE !== 'flat';
    const V = honest ? L3R_VALUES.honest : L3R_VALUES.flat;
    SUBGROUPS.forEach(d=>{
      const v = V[d.id] || {neut:0,mono:0};
      d.neut = Math.round(v.neut*10)/10; d.mono = Math.round(v.mono*10)/10;
      const _t=L3R_TOTAL[d.id], _s=(_t&&_t>0)?Math.round(100*d.ng/_t):null;
      d.note = 'Reactome: '+d.name+'\\n'+d.g+'\\nNeut='+d.neut+' · Mono='+d.mono+' · n='+d.ng+' genes'
        + (honest?' (counted once)':' (double-counted)')
        + (_s===null?'':'\\nmito-specificity: '+d.ng+'/'+_t+' = '+_s+'% '+(_s>=50?'(core)':_s>=15?'(partial)':'(shared)'));
    });
  }
  applyMode();"""
sub(old_note, new_note, "L3R_VALUES + applyMode")

# 2) re-apply the mode on every render (so the global toggle redraws correctly)
old_render = """  function renderAll(){
    drawReactome('reactome-svg-neut', 'neut');"""
new_render = """  function renderAll(){
    applyMode();
    drawReactome('reactome-svg-neut', 'neut');"""
sub(old_render, new_render, "renderAll applyMode")

# 3) register renderAll on the global redraw bus
old_reg = """  buildChecks();
  renderAll();
})();"""
new_reg = """  buildChecks();
  renderAll();
  window.vizRegister(renderAll);
})();"""
sub(old_reg, new_reg, "vizRegister renderAll")

open(F, 'w').write(html)
print("wrote", F, len(html), "bytes")
