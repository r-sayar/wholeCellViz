#!/usr/bin/env python3
"""
Swap the main multilevel viz's Level 2 (old D3 circular TCA) for the new
Escher-baseline implementation. NON-IDEMPOTENT: asserts each anchor appears
exactly once, writes a .bak, then patches.

Run from project root:  python3 analysis/integrate_escher_level2.py
"""
import os, shutil, sys

ROOT = os.path.join(os.path.dirname(__file__), '..')
VIZ = os.path.join(ROOT, 'results', 'transcriptome_multilevel_viz.html')
BUNDLE = os.path.join(ROOT, 'results', 'escher_tca_inline.js')

def replace_once(s, old, new, label):
    n = s.count(old)
    assert n == 1, f'[{label}] expected exactly 1 match, found {n}'
    return s.replace(old, new)

with open(VIZ) as f:
    html = f.read()
with open(BUNDLE) as f:
    bundle = f.read()

# already integrated?  bail loudly
assert 'escher.min.js' not in html, 'Escher already integrated; aborting.'

# 1) head: load Escher css + js right after the d3 script tag
html = replace_once(
    html,
    '<script src="https://cdn.jsdelivr.net/npm/d3@7/dist/d3.min.js"></script>\n',
    '<script src="https://cdn.jsdelivr.net/npm/d3@7/dist/d3.min.js"></script>\n'
    '<link rel="stylesheet" href="https://unpkg.com/escher@1.7.3/dist/builder.css">\n'
    '<script src="https://unpkg.com/escher@1.7.3/dist/escher.min.js"></script>\n',
    'head-libs')

# 2) css: Escher container + hide top toolbar/search (keep zoom buttons)
html = replace_once(
    html,
    '#tca-flux-val{font-size:12px;font-weight:600;color:var(--accent);white-space:nowrap}\n',
    '#tca-flux-val{font-size:12px;font-weight:600;color:var(--accent);white-space:nowrap}\n'
    '/* ── Level 2 Escher container ── */\n'
    '#tca-escher{width:100%;height:520px;position:relative;border-radius:10px;overflow:hidden;background:#fff}\n'
    '.escher-tca .menu-bar,.escher-tca .search-bar{display:none!important}\n',
    'css-block')

# 3) markup: swap the D3 mount point for the Escher container
html = replace_once(
    html,
    '<div class="card"><div id="tca-wrap"></div></div>',
    '<div class="card"><div id="tca-escher" class="escher-tca"></div></div>',
    'markup')

# 4) js: replace the whole initTCA block (between the L2 and L3 banners)
L2 = ('// ════════════════════════════════════════════════════\n'
      '// LEVEL 2 — TCA Cycle (D3 circular arcs + particle flux animation)\n'
      '// ════════════════════════════════════════════════════\n')
L3 = ('// ════════════════════════════════════════════════════\n'
      '// LEVEL 3 — Mitochondrial pathways (Tabula Sapiens)\n')

i = html.find(L2); j = html.find(L3)
assert i != -1, 'L2 banner not found'
assert j != -1, 'L3 banner not found'
assert i < j, 'banners out of order'

new_L2 = ('// ═'*52 + '\n'
          '// LEVEL 2 — TCA Cycle (Escher metabolic-map baseline + original encodings)\n'
          '// ═'*52 + '\n')
# normalise banner rule length to a single full-width line
new_L2 = ('//' + ' ' + '═'*52 + '\n'
          '// LEVEL 2 — TCA Cycle (Escher metabolic-map baseline + original encodings)\n'
          '//' + ' ' + '═'*52 + '\n')

html = html[:i] + new_L2 + bundle + '\n\n' + html[j:]

shutil.copy(VIZ, VIZ + '.bak')
with open(VIZ, 'w') as f:
    f.write(html)
print('patched', os.path.relpath(VIZ), '(backup at .bak)')
