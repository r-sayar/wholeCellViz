#!/usr/bin/env python3
"""
Concatenate vendor/escher@1.7.3.js + analysis/escher_fork_extensions.js
into results/escher-fork.js.

Also rebuilds results/prototype_escher_tca.html and the inline bundle
(reusing build_escher_tca_map.py logic) so the prototype uses the fork too.

Run from project root:  python3 analysis/build_escher_fork.py
"""
import json, math, os, sys

ROOT = os.path.dirname(os.path.dirname(__file__))

BASE  = os.path.join(ROOT, 'vendor', 'escher@1.7.3.js')
EXT   = os.path.join(ROOT, 'analysis', 'escher_fork_extensions.js')
OUT   = os.path.join(ROOT, 'results', 'escher-fork.js')

with open(BASE) as f:  base = f.read()
with open(EXT)  as f:  ext  = f.read()

fork = base + '\n\n// ── Escher Fork Extensions ──────────────────────────────────\n' + ext
with open(OUT, 'w') as f: f.write(fork)
print(f'wrote results/escher-fork.js  ({len(fork)//1024} KB)')
