#!/usr/bin/env python3
"""
Build a custom, human-oriented TCA-cycle Escher map (JSON) and emit a
standalone prototype HTML that renders it with escher.min.js (CDN) and then
layers ALL of the original Level-2 encodings on top of Escher's SVG:

  - 3-layer uncertainty band (halo / estimate / lower-bound) per reaction
  - particle-flux animation along each reaction
  - flux-coupling k slider (equal speed -> speed proportional to PSM)
  - SDHA hero highlight (amber)
  - cofactor outputs (NADH / CO2 / GTP / FADH2) -- native Escher metabolites
  - Acetyl-CoA input
  - tooltips + honesty banners

The overlay is appended INTO Escher's zoom group, so it inherits Escher's
pan/zoom transform and stays aligned with the map in map-coordinate space.

Run:  python3 analysis/build_escher_tca_map.py
Out:  results/prototype_escher_tca.html
"""
import json, math, os

CX, CY, RING = 620, 520, 300        # ring center + radius (map coords)
COF = 96                            # cofactor offset outside the ring

# ---- TCA reactions (ordered around the cycle) ---------------------------
# rna = Tabula Sapiens classical monocyte mean expression (log-normalised counts)
# neut = neutrophil mean (for tooltip context)
RXNS = [
    dict(bigg='CS',     gene='CS',     rna=0.756, neut=0.109, src='OAA',  tgt='Cit',
         name='Citrate synthase',           rxn='OAA + Acetyl-CoA -> Citrate',
         cof=[], inp='Acetyl-CoA'),
    dict(bigg='ACONT',  gene='ACO2',   rna=0.625, neut=0.039, src='Cit',  tgt='Iso',
         name='Aconitase 2',                rxn='Citrate -> Isocitrate', cof=[]),
    dict(bigg='ICDHyr', gene='IDH2',   rna=0.808, neut=0.023, src='Iso',  tgt='aKG',
         name='Isocitrate dehydrogenase 2', rxn='Isocitrate -> alpha-KG',
         cof=['NADH', 'CO2']),
    dict(bigg='AKGDH',  gene='OGDH',   rna=0.919, neut=0.167, src='aKG',  tgt='SCoA',
         name='alpha-KG dehydrogenase',     rxn='alpha-KG -> Succinyl-CoA',
         cof=['NADH', 'CO2']),
    dict(bigg='SUCOAS', gene='SUCLA2', rna=0.265, neut=0.009, src='SCoA', tgt='Suc',
         name='Succinyl-CoA synthetase',    rxn='Succinyl-CoA -> Succinate',
         cof=['GTP']),
    dict(bigg='SUCDi',  gene='SDHA',   rna=1.099, neut=0.034, src='Suc',  tgt='Fum', hero=True,
         name='Succinate dehydrogenase (Complex II)',
         rxn='Succinate -> Fumarate', cof=['FADH2']),
    dict(bigg='FUM',    gene='FH',     rna=0.217, neut=0.005, src='Fum',  tgt='Mal',
         name='Fumarate hydratase',         rxn='Fumarate -> Malate', cof=[]),
    dict(bigg='MDH',    gene='MDH2',   rna=1.380, neut=0.069, src='Mal',  tgt='OAA',
         name='Malate dehydrogenase 2',     rxn='Malate -> Oxaloacetate',
         cof=['NADH']),
]

MET_NAME = {
    'OAA': 'Oxaloacetate', 'Cit': 'Citrate', 'Iso': 'Isocitrate',
    'aKG': 'alpha-Ketoglutarate', 'SCoA': 'Succinyl-CoA', 'Suc': 'Succinate',
    'Fum': 'Fumarate', 'Mal': 'Malate',
}
ORDER = ['OAA', 'Cit', 'Iso', 'aKG', 'SCoA', 'Suc', 'Fum', 'Mal']

# ---- ring coordinates for the 8 primary metabolites ---------------------
met_xy = {}
for i, m in enumerate(ORDER):
    a = math.radians(-90 + i * 45)
    met_xy[m] = (CX + RING * math.cos(a), CY + RING * math.sin(a), a)

nodes = {}
reactions = {}
nid = 1
seg_uid = 1   # segment ids must be globally unique across the whole map
def add_node(d):
    global nid
    k = str(nid); nid += 1
    nodes[k] = d
    return k

# primary metabolite nodes
met_id = {}
for m in ORDER:
    x, y, a = met_xy[m]
    met_id[m] = add_node(dict(
        node_type='metabolite', x=x, y=y, bigg_id=m, name=MET_NAME[m],
        label_x=x + 12, label_y=y - 14, node_is_primary=True))

def outward(x, y, dist):
    dx, dy = x - CX, y - CY
    n = math.hypot(dx, dy) or 1
    return x + dx / n * dist, y + dy / n * dist

# reactions + midmarkers + cofactor/input secondary metabolites
rid = 1000
for r in RXNS:
    sx, sy, _ = met_xy[r['src']]
    tx, ty, _ = met_xy[r['tgt']]
    mx, my = (sx + tx) / 2, (sy + ty) / 2          # chord midpoint
    mid = add_node(dict(node_type='midmarker', x=mx, y=my))

    segs = {}
    def seg(a, b):
        global seg_uid
        segs[str(seg_uid)] = dict(from_node_id=a, to_node_id=b, b1=None, b2=None)
        seg_uid += 1
    seg(met_id[r['src']], mid)
    seg(mid, met_id[r['tgt']])

    mets = [dict(coefficient=-1, bigg_id=r['src']),
            dict(coefficient=1,  bigg_id=r['tgt'])]

    # cofactor product nodes branch outward from the midmarker
    cof_list = list(r.get('cof', []))
    for j, c in enumerate(cof_list):
        spread = (j - (len(cof_list) - 1) / 2) * 46
        bx, by = outward(mx, my, COF)
        # nudge tangentially so two cofactors don't overlap
        ang = math.atan2(my - CY, mx - CX) + math.pi / 2
        bx += math.cos(ang) * spread
        by += math.sin(ang) * spread
        cn = add_node(dict(node_type='metabolite', x=bx, y=by, bigg_id=c,
                           name=c, label_x=bx + 8, label_y=by + 4,
                           node_is_primary=False))
        seg(mid, cn)
        mets.append(dict(coefficient=1, bigg_id=c))

    # acetyl-CoA input branch (reactant), drawn inward
    if r.get('inp'):
        ix, iy = outward(mx, my, COF)
        cn = add_node(dict(node_type='metabolite', x=ix, y=iy, bigg_id='AcCoA',
                           name=r['inp'], label_x=ix + 8, label_y=iy + 4,
                           node_is_primary=False))
        seg(cn, mid)
        mets.append(dict(coefficient=-1, bigg_id='AcCoA'))

    lx, ly = outward(mx, my, 30)
    reactions[str(rid)] = dict(
        name=r['name'], bigg_id=r['bigg'], reversibility=False,
        label_x=lx, label_y=ly, gene_reaction_rule=r['gene'],
        genes=[dict(bigg_id=r['gene'], name=r['gene'])],
        metabolites=mets, segments=segs)
    rid += 1

canvas = dict(x=0, y=0, width=1240, height=1040)
mapjson = [
    dict(schema='https://escher.github.io/escher/jsonschema/1-0-0#',
         homepage='https://escher.github.io', map_id='tca_human',
         map_name='TCA cycle (human, blood proxy)',
         map_description='Custom TCA map for transcriptome viz'),
    dict(reactions=reactions, nodes=nodes, text_labels={}, canvas=canvas),
]

# reaction_data = Tabula Sapiens monocyte RNA (drives Escher color + fork band width)
reaction_data = {r['bigg']: r['rna'] for r in RXNS}
overlay_meta = {r['bigg']: dict(
    gene=r['gene'], rna=r['rna'], neut=r['neut'], name=r['name'], rxn=r['rxn'],
    hero=bool(r.get('hero')), cof=r.get('cof', []), inp=r.get('inp', ''),
) for r in RXNS}

OUT = os.path.join(os.path.dirname(__file__), '..', 'results',
                   'prototype_escher_tca.html')

HTML = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Level 2 - TCA on Escher (prototype)</title>
<meta name="viewport" content="width=device-width,initial-scale=1">
<link rel="stylesheet" href="https://unpkg.com/escher@1.7.3/dist/builder.css">
<style>
  :root{--accent:#2563eb;--hero:#d97706;--muted:#64748b}
  body{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
       margin:0;background:#f8fafc;color:#0f172a}
  .wrap{max-width:980px;margin:0 auto;padding:20px}
  h1{font-size:20px;margin:0 0 4px}
  .sd{color:#334155;font-size:14px;line-height:1.5;margin:6px 0}
  .warn{background:#fffbeb;border:1px solid #fde68a;color:#92400e;
        border-radius:8px;padding:8px 12px;font-size:12.5px;margin:10px 0}
  .disc{color:var(--muted);font-size:12px;font-style:italic;margin:8px 0}
  .card{background:#fff;border:1px solid #e2e8f0;border-radius:12px;
        padding:8px;box-shadow:0 1px 3px rgba(0,0,0,.05)}
  #escher-tca{width:100%;height:560px;position:relative;border-radius:10px;overflow:hidden}
  .flux-ctrl{display:flex;align-items:center;gap:10px;margin:12px 0 6px;flex-wrap:wrap}
  .flux-ctrl .fc-lbl{font-size:10px;font-weight:700;letter-spacing:.06em;
        text-transform:uppercase;color:var(--muted)}
  .flux-ctrl input[type=range]{width:180px;accent-color:var(--accent);cursor:pointer}
  .flux-ctrl .fc-end{font-size:11px;color:var(--muted);white-space:nowrap}
  #tca-flux-val{font-size:12px;font-weight:600;color:var(--accent)}
  .legend{display:flex;flex-wrap:wrap;gap:14px;margin-top:10px;font-size:12px}
  .li{display:flex;align-items:center;gap:6px}
  .ld{width:16px;height:8px;border-radius:3px}
  /* Escher chrome we don't want in an embedded panel */
  .escher-tca .menu-bar,.escher-tca .search-bar{display:none!important}
  #tca-tip{position:fixed;pointer-events:none;z-index:9999;display:none;
    background:#0f172a;color:#fff;font-size:11px;line-height:1.4;padding:7px 9px;
    border-radius:6px;max-width:260px;white-space:pre-line;box-shadow:0 4px 14px rgba(0,0,0,.3)}
</style></head>
<body><div class="wrap">
  <h1>Level 2 - SDHA in the TCA Cycle (Escher baseline)</h1>
  <p class="sd">The TCA cycle rendered by <strong>Escher</strong> (the metabolic-map engine),
  with our original encodings layered on top.
  <span style="color:var(--hero);font-weight:600">SDHA is the hero enzyme</span> (amber).
  Arc color = blood PSM proxy. The <strong>3-layer band</strong> (halo / estimate / lower bound)
  and <strong>particle speed</strong> (flux hypothesis) overlay Escher's arrows.</p>
  <div class="warn">&#9888; Arrow color &amp; band = expression range (blood PSM proxy).
  Particle speed = flux hypothesis. Neither is measured reaction flux.</div>
  <div class="card"><div id="escher-tca" class="escher-tca"></div></div>
  <div class="flux-ctrl">
    <span class="fc-lbl">Flux coupling k</span>
    <span class="fc-end">Equal (0)</span>
    <input type="range" id="tca-flux" min="0" max="1" step="0.01" value="0">
    <span class="fc-end">&#8733; Protein (1)</span>
    <span id="tca-flux-val"></span>
  </div>
  <p class="disc">&#9888; Real flux requires 13C-MFA or FBA - not derivable from proteomics alone.</p>
  <div class="legend">
    <div class="li"><div class="ld" style="background:#93c5fd;border:1.5px solid #1a3c6e"></div>Enzyme arc - color = PSM</div>
    <div class="li"><div class="ld" style="background:var(--hero)"></div>SDHA (hero) - amber, also ETC Complex II</div>
    <div class="li"><div class="ld" style="background:#7c3aed"></div>NADH / CO2 output</div>
    <div class="li"><div class="ld" style="background:#16a34a"></div>Acetyl-CoA in / GTP out</div>
    <div class="li" style="color:var(--muted)">Particle speed = flux hypothesis (slider)</div>
  </div>
</div>
<div id="tca-tip"></div>
<script src="https://unpkg.com/escher@1.7.3/dist/escher.min.js"></script>
<script>
const TCA_MAP = __MAP__;
const TCA_RXN_DATA = __RXNDATA__;
const TCA_META = __META__;
__OVERLAY_JS__
</script>
</body></html>
"""

with open(os.path.join(os.path.dirname(__file__), 'escher_tca_overlay.js')) as f:
    overlay_js = f.read()

html = (HTML
        .replace('__MAP__', json.dumps(mapjson))
        .replace('__RXNDATA__', json.dumps(reaction_data))
        .replace('__META__', json.dumps(overlay_meta))
        .replace('__OVERLAY_JS__', overlay_js))

with open(OUT, 'w') as f:
    f.write(html)
print('wrote', os.path.relpath(OUT))

# inline bundle for pasting into the main multilevel viz (data consts + overlay)
INLINE = os.path.join(os.path.dirname(__file__), '..', 'results',
                      'escher_tca_inline.js')
bundle = ('// AUTO-GENERATED by analysis/build_escher_tca_map.py - do not edit by hand\n'
          'const TCA_MAP = ' + json.dumps(mapjson) + ';\n'
          'const TCA_RXN_DATA = ' + json.dumps(reaction_data) + ';\n'
          'const TCA_META = ' + json.dumps(overlay_meta) + ';\n'
          + overlay_js)
with open(INLINE, 'w') as f:
    f.write(bundle)
print('wrote', os.path.relpath(INLINE))
print('reactions:', len(reactions), ' nodes:', len(nodes))
