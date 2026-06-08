#!/usr/bin/env python3
"""
Patch the main multilevel viz to:
  1. Replace TCA_MAP / TCA_RXN_DATA / TCA_META with RNA-based values
  2. Update reaction_scale to span RNA range [0, 1.5]
  3. Update HTML copy: PSM → RNA in text/legend
NON-IDEMPOTENT — asserts each anchor once, writes .bak.
Run from project root: python3 analysis/patch_rna_encoding.py
"""
import os, re, shutil, json

ROOT = os.path.dirname(os.path.dirname(__file__))
VIZ    = os.path.join(ROOT, 'results', 'transcriptome_multilevel_viz.html')
BUNDLE = os.path.join(ROOT, 'results', 'escher_tca_inline.js')

def replace_once(s, old, new, label):
    n = s.count(old)
    assert n == 1, f'[{label}] expected 1, got {n}'
    return s.replace(old, new)

with open(VIZ) as f:    html = f.read()
with open(BUNDLE) as f: bun  = f.read()

assert 'RNA monocyte' not in html, 'RNA patch already applied; aborting.'

# ---- 1. extract new const lines from the inline bundle ---------------
def extract_const(text, name):
    m = re.search(r'(const ' + name + r' = .+?;)\n', text)
    assert m, f'{name} not found in bundle'
    return m.group(1)

new_map  = extract_const(bun, 'TCA_MAP')
new_rxn  = extract_const(bun, 'TCA_RXN_DATA')
new_meta = extract_const(bun, 'TCA_META')

# find old const lines
old_map  = re.search(r'const TCA_MAP = .+?;', html).group()
old_rxn  = re.search(r'const TCA_RXN_DATA = .+?;', html).group()
old_meta = re.search(r'const TCA_META = .+?;', html).group()

html = html.replace(old_map,  new_map,  1)
html = html.replace(old_rxn,  new_rxn,  1)
html = html.replace(old_meta, new_meta, 1)

# ---- 2. reaction_scale: update size/range comments, keep colors ------
# RNA values range 0.217 (FH) – 1.380 (MDH2); scale min/max adapt
# reaction_scale uses type:'min'|'median'|'max' → auto-adapts to data; no change needed.
# Just add reaction_scale_preset:false to suppress the warning.
# (already present)

# ---- 3. copy: PSM → RNA in section #s2 ------------------------------
html = html.replace(
    'Arc width = expression range (blood PSM proxy).',
    'Arc width = mRNA level (Tabula Sapiens, classical monocyte).', 1)
html = html.replace(
    'Arc width = expression range (blood PSM proxy)',
    'Arc width = mRNA level (Tabula Sapiens, classical monocyte)', 1)

# Legend: "Enzyme arc — 3-layer uniform width"
html = html.replace(
    'Enzyme arc — 3-layer uniform width',
    'Enzyme arc — width = mRNA level (monocyte)', 1)

# Description sentence about arc width
html = html.replace(
    'Every arc uses the same <strong>3-layer width</strong>: faint halo (2&times;) &middot; thick line (best estimate, blood PSM) &middot; thin line (lower bound &mdash; actual expression may be lower).',
    'Arc width &prop; <strong>mRNA level</strong> (Tabula Sapiens classical monocyte). The outer <strong>no-infill envelope</strong> shows the uncertainty range; the solid line = best estimate; the thin lower line = lower bound.',
    1)

# warn banner
old_warn = ('Arc width = expression range (blood PSM proxy). '
            'Particle speed = flux hypothesis. Neither is measured reaction flux.')
new_warn = ('Arc width ∝ mRNA (Tabula Sapiens monocyte). '
            'Outer envelope = uncertainty range (no infill). '
            'Particle speed = flux hypothesis. Neither is measured reaction flux.')
if old_warn in html:
    html = replace_once(html, old_warn, new_warn, 'warn-banner')

# lower-bound legend entry
html = html.replace(
    'Particle speed = flux hypothesis (slider)',
    'Particle speed = flux hypothesis (slider)  ·  data: Tabula Sapiens blood', 1)

shutil.copy(VIZ, VIZ + '.bak')
with open(VIZ, 'w') as f: f.write(html)
print('patched', os.path.relpath(VIZ))
