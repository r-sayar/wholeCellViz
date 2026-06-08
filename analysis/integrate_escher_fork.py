#!/usr/bin/env python3
"""
Upgrade the main multilevel viz to use the Escher fork:
  1. Swap CDN escher.min.js  → local  escher-fork.js
  2. Drop the builder.css CDN link (fork still works without it; styles
     are already in our <style> block)  — actually keep it for now
  3. Replace the 200-line overlay initEscherTCA with the clean fork-options call

NON-IDEMPOTENT — asserts each anchor appears exactly once.
Run from project root:  python3 analysis/integrate_escher_fork.py
"""
import os, shutil

ROOT = os.path.dirname(os.path.dirname(__file__))
VIZ  = os.path.join(ROOT, 'results', 'transcriptome_multilevel_viz.html')

def replace_once(s, old, new, label):
    n = s.count(old)
    assert n == 1, f'[{label}] expected 1 match, got {n}'
    return s.replace(old, new)

with open(VIZ) as f:
    html = f.read()

assert 'escher-fork.js' not in html, 'Fork already integrated; aborting.'

# 1) swap CDN reference to local fork
html = replace_once(
    html,
    '<script src="https://unpkg.com/escher@1.7.3/dist/escher.min.js"></script>',
    '<script src="escher-fork.js"></script>',
    'cdn-swap')

# 2) replace the old overlay block with a clean fork-options Builder call.
#    Anchor: from the overlay comment block through the Level 3 banner mark.
OLD_INIT = (
    '// ============================================================\n'
    '// Level 2 - Escher baseline + original encodings layered on top\n'
    '// Expects globals: TCA_MAP, TCA_RXN_DATA, TCA_META, and window.escher\n'
    '// ============================================================\n'
)
L3_MARK = (
    '// ════'
    # The L3 banner starts with ════ — find the first occurrence AFTER old init
)

# Find start and end of the old overlay block
i_start = html.index(OLD_INIT)
# End = the first "// ════" line that appears AFTER i_start (= Level 3 banner)
# The Level 3 banner is "// ════....\n// LEVEL 3 —"
L3_BANNER = '// ════════════════════════════════════════════════════\n// LEVEL 3 — Mitochondrial'
i_end = html.index(L3_BANNER, i_start)

old_block = html[i_start:i_end]

NEW_INIT = (
    '// ============================================================\n'
    '// Level 2 — TCA Cycle (escher-fork: all encodings as native options)\n'
    '// ============================================================\n'
    '(function initEscherTCA(){\n'
    '  const HOST = document.getElementById(\'tca-escher\');\n'
    '  if(!HOST || !window.escher) return;\n'
    '  escher.Builder(TCA_MAP, null, null, escher.libs.d3_select(HOST), {\n'
    '    menu: \'zoom\',\n'
    '    scroll_behavior: \'none\',\n'
    '    enable_editing: false,\n'
    '    enable_keys: false,\n'
    '    enable_tooltips: false,\n'
    '    never_ask_before_quit: true,\n'
    '    fill_screen: false,\n'
    '    reaction_data:  TCA_RXN_DATA,\n'
    '    reaction_styles: [\'color\', \'text\'],\n'
    '    reaction_scale: [\n'
    '      {type:\'min\',    color:\'#93c5fd\', size:12},\n'
    '      {type:\'median\', color:\'#3b82f6\', size:12},\n'
    '      {type:\'max\',    color:\'#1a3c6e\', size:12},\n'
    '    ],\n'
    '    reaction_scale_preset: false,\n'
    '    reaction_no_data_color: \'#cbd5e1\',\n'
    '    hide_secondary_metabolites: false,\n'
    '    // ── fork extensions ─────────────────────────────────────\n'
    '    reaction_band:        { enabled: true },\n'
    '    flux_particles:       { enabled: true, count: 2, base_speed: 0.28 },\n'
    '    flux_coupling_slider: \'tca-flux\',\n'
    '    flux_coupling_label:  \'tca-flux-val\',\n'
    '    hero_reactions:       [\'SUCDi\'],\n'
    '    hero_color:           \'#d97706\',\n'
    '    reaction_metadata:    TCA_META,\n'
    '    page_tooltip:         true,\n'
    '    host_element:         HOST,\n'
    '  });\n'
    '})();\n'
    '\n'
)

html = html[:i_start] + NEW_INIT + html[i_end:]

shutil.copy(VIZ, VIZ + '.bak')
with open(VIZ, 'w') as f:
    f.write(html)
print('patched', os.path.relpath(VIZ))
print(f'old block was {len(old_block)} chars → new block {len(NEW_INIT)} chars')
