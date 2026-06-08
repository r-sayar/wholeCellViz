"""
Phase 3: make Level 4 (GO CC compartments) quantitatively honest, wired to the
global flat↔counted-once toggle (window.VIZ_MODE), mirroring Levels 3 and 3½.

Gene universe = mito-annotated genes in go_gene2slim (1116 genes ×9 CC terms).
Expression = Tabula Sapiens classical monocyte (ts_blood_celltype_means.tsv).
  flat[term]   = Σ classical_mean(g)          — genes in multiple terms double-counted
  honest[term] = Σ classical_mean(g)/k(g)     — k = # of the 9 terms containing g; conserves

Not idempotent (asserts each patch matches once).
"""
import csv, json
from collections import defaultdict

F = 'results/transcriptome_multilevel_viz.html'

CC_TERMS = {
    'GO:0005739': 'Mitochondrion',
    'GO:0005829': 'Cytosol',
    'GO:0005634': 'Nucleus',
    'GO:0005886': 'Plasma Membrane',
    'GO:0005783': 'Endoplasmic Reticulum',
    'GO:0005777': 'Peroxisome',
    'GO:0005576': 'Extracellular Region',
    'GO:0005794': 'Golgi Apparatus',
    'GO:0005856': 'Cytoskeleton',
}

# gene -> set of cc terms
gene_cc = defaultdict(set)
with open('data/go_gene2slim.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['go_id'] in CC_TERMS:
            gene_cc[r['symbol']].add(r['go_id'])

# gene -> classical_mean (TS blood)
expr = {}
with open('data/ts_blood_celltype_means.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['symbol'] in gene_cc:
            expr[r['symbol']] = float(r['classical_mean'])

k = {g: len(gene_cc[g]) for g in gene_cc if g in expr}
flat_n = defaultdict(float)
honest_n = defaultdict(float)
gene_ct = defaultdict(int)
for g, v in expr.items():
    kg = k.get(g, 1)
    for term in gene_cc[g]:
        flat_n[term] += v
        honest_n[term] += v / kg
        gene_ct[term] += 1

tot = sum(expr.values())
print(f"genes: {len(expr)}, total RNA={tot:.1f}")
print(f"Σflat={sum(flat_n.values()):.1f} ({sum(flat_n.values())/tot:.3f}x)  "
      f"Σhonest={sum(honest_n.values()):.1f} ({sum(honest_n.values())/tot:.4f}x)")

L4_VALUES = {
    'flat':   {tid: {'n': round(flat_n[tid], 2),   'genes': gene_ct[tid]} for tid in CC_TERMS},
    'honest': {tid: {'n': round(honest_n[tid], 2), 'genes': gene_ct[tid]} for tid in CC_TERMS},
}
vjson = json.dumps(L4_VALUES, separators=(',', ':'))
print(f"L4_VALUES: {len(vjson)} bytes")

# ── Build replacement IIFE ─────────────────────────────────────
# Static metadata per compartment (everything except n, which is mode-dependent).
# Note text is rebuilt per draw.
L4_META_JS = """  const L4_META = [
    {id:'GO:0005739', name:'Mitochondrion\\n✦ SDHA', hero:true},
    {id:'GO:0005829', name:'Cytosol',                hero:false},
    {id:'GO:0005634', name:'Nucleus',                hero:false},
    {id:'GO:0005886', name:'Plasma\\nMembrane',      hero:false},
    {id:'GO:0005783', name:'Endoplasmic\\nReticulum',hero:false},
    {id:'GO:0005777', name:'Peroxisome',             hero:false},
    {id:'GO:0005576', name:'Extracellular\\nRegion', hero:false},
    {id:'GO:0005794', name:'Golgi\\nApparatus',      hero:false},
    {id:'GO:0005856', name:'Cytoskeleton',           hero:false},
  ];"""

NEW_IIFE = f"""// ════════════════════════════════════════════════════
(function initCell(){{
  const container = document.getElementById('cell-svg').parentElement;
  const W = Math.max(260, Math.min(container.clientWidth - 4, 480));
  const H = 360;

{L4_META_JS}
  // honest (1/k counted-once) vs flat (double-counted) RNA per GO CC term,
  // wired to the global flat↔counted-once toggle. Gene universe = mito-annotated
  // genes in GO Slim × Tabula Sapiens classical monocyte.
  const L4_VALUES = {vjson};

  function drawCell() {{
    const mode = window.VIZ_MODE !== 'flat' ? 'honest' : 'flat';
    const vals = L4_VALUES[mode];
    const ccData = L4_META.map(m => {{
      const v = vals[m.id] || {{n:0, genes:0}};
      return {{
        name: m.name, hero: m.hero, n: v.n,
        note: m.id + ' · ' + m.name.replace('\\n',' ') + '\\nRNA total = ' + v.n.toFixed(1)
          + '  n=' + v.genes + ' genes'
          + (m.id==='GO:0005739' ? '\\n✦ SDHA (Complex II) lives here' : '')
          + (mode==='flat' ? '  (double-counted)' : '  (counted once)')
      }};
    }});

    const svg = d3.select('#cell-svg');
    svg.attr('width', W).attr('height', H);
    svg.selectAll('*').remove();

    const root = d3.hierarchy({{name:'cell', children:ccData}}).sum(d=>d.n);
    d3.treemap().size([W, H-16]).padding(3).round(true)(root);

    svg.selectAll('rect.cw').data(root.leaves()).join('rect').attr('class','cw')
      .attr('x',d=>d.x0).attr('y',d=>d.y0)
      .attr('width',d=>d.x1-d.x0).attr('height',d=>d.y1-d.y0)
      .attr('fill',d=>d.data.hero?'#d97706':'#3b6cb7')
      .attr('stroke','#fff').attr('stroke-width',2)
      .attr('rx',3).attr('opacity',.90)
      .style('cursor','pointer')
      .on('mouseover',(e,d)=>showTip(e,d.data.note))
      .on('mousemove',moveTip).on('mouseout',hideTip);

    svg.selectAll('g.cw').data(root.leaves()).join('g').attr('class','cw')
      .each(function(d){{
        const tw=d.x1-d.x0, th=d.y1-d.y0;
        if(tw<28||th<16) return;
        const fs=Math.max(7,Math.min(11,tw/6,th/2.6));
        const lines=d.data.name.split('\\n');
        const mx=(d.x0+d.x1)/2, my=(d.y0+d.y1)/2;
        const yTop=my-(lines.length-1)*fs*0.65;
        lines.forEach((ln,i)=>{{
          d3.select(this).append('text')
            .attr('x',mx).attr('y',yTop+i*fs*1.3)
            .attr('text-anchor','middle').attr('dominant-baseline','middle')
            .attr('pointer-events','none').attr('font-size',fs)
            .attr('font-weight',d.data.hero?'700':'400')
            .attr('fill','#fff').text(ln);
        }});
      }});

    svg.append('text').attr('x',W/2).attr('y',H-3)
      .attr('text-anchor','middle').attr('font-size',8).attr('fill','#64748b').attr('font-style','italic')
      .text(mode==='flat'
        ? 'area ∝ total RNA (double-counted) · mito-annotated genes · GO CC × Tabula Sapiens'
        : 'area ∝ RNA counted once (1/k split) · mito-annotated genes · GO CC × Tabula Sapiens');

    // ── Radial view ──────────────────────────────────────────────
    const Rr = 190, Wr = Rr*2+100, Hr = Rr*2+100, cxr = Wr/2, cyr = Hr/2;
    const svgR = d3.select('#cell-radial-svg');
    svgR.attr('width', Wr).attr('height', Hr);
    svgR.selectAll('*').remove();
    const maxN  = d3.max(ccData, d => d.n);
    const logSC = v => Math.log1p(v) / Math.log1p(maxN);
    const n4    = ccData.length;
    const aS4   = (Math.PI * 2) / n4;

    [0.25,0.5,0.75,1].forEach(r =>
      svgR.append('circle').attr('cx',cxr).attr('cy',cyr).attr('r',r*Rr)
        .attr('fill','none').attr('stroke','#e2e8f0').attr('stroke-width',0.5).attr('opacity',0.6));
    ccData.forEach((d,i) => {{
      const a = aS4*i - Math.PI/2;
      svgR.append('line').attr('x1',cxr).attr('y1',cyr)
        .attr('x2',cxr+Math.cos(a)*Rr).attr('y2',cyr+Math.sin(a)*Rr)
        .attr('stroke','#e2e8f0').attr('stroke-width',0.5).attr('opacity',0.5);
    }});

    const lineGen4 = d3.lineRadial()
      .angle((d,i) => aS4*i)
      .radius(d => logSC(d.n) * Rr)
      .curve(d3.curveLinearClosed);
    svgR.append('path').datum(ccData)
      .attr('d', lineGen4)
      .attr('transform', `translate(${{cxr}},${{cyr}}) rotate(-90)`)
      .attr('fill','#3b6cb7').attr('fill-opacity',0.25)
      .attr('stroke','#3b6cb7').attr('stroke-width',1.5);

    ccData.forEach((d,i) => {{
      if (!d.hero) return;
      const a0 = aS4*i - Math.PI/2, rh = logSC(d.n)*Rr;
      svgR.append('line').attr('x1',cxr).attr('y1',cyr)
        .attr('x2',cxr+Math.cos(a0)*rh).attr('y2',cyr+Math.sin(a0)*rh)
        .attr('stroke','#d97706').attr('stroke-width',3).attr('opacity',0.9);
      svgR.append('circle').attr('cx',cxr+Math.cos(a0)*rh).attr('cy',cyr+Math.sin(a0)*rh)
        .attr('r',5).attr('fill','#d97706');
    }});

    ccData.forEach((d,i) => {{
      const a = aS4*i - Math.PI/2, r = logSC(d.n)*Rr;
      const x = cxr+Math.cos(a)*r, y = cyr+Math.sin(a)*r;
      svgR.append('circle').attr('cx',x).attr('cy',y).attr('r',4.5)
        .attr('fill',d.hero?'#d97706':'#3b6cb7').attr('stroke','#fff').attr('stroke-width',1)
        .style('cursor','pointer')
        .on('mouseover',e=>showTip(e,d.note))
        .on('mousemove',moveTip).on('mouseout',hideTip);
      const lx4 = cxr+Math.cos(a)*(Rr+16), ly4 = cyr+Math.sin(a)*(Rr+16);
      const shortName = d.name.replace('\\n',' ');
      svgR.append('text').attr('x',lx4).attr('y',ly4)
        .attr('text-anchor',Math.cos(a)>0.1?'start':Math.cos(a)<-0.1?'end':'middle')
        .attr('dominant-baseline','middle').attr('font-size',8.5).attr('fill','#475569')
        .attr('font-weight',d.hero?'700':'400')
        .text(shortName);
    }});

    svgR.append('text').attr('x',Wr/2).attr('y',Hr-4)
      .attr('text-anchor','middle').attr('font-size',8).attr('fill','#64748b').attr('font-style','italic')
      .text(mode==='flat'
        ? 'petal radius ∝ log(RNA) · double-counted · GO CC · classical monocyte'
        : 'petal radius ∝ log(RNA counted once) · GO CC · classical monocyte');
  }}

  drawCell();
  window.vizRegister(drawCell);
}})();"""

# ── Patch ──────────────────────────────────────────────────────
html = open(F).read()

old_iife_start = '// ════════════════════════════════════════════════════\n(function initCell(){'
old_iife_end   = '})();\n\nfunction setL4View(v) {'

start_idx = html.index(old_iife_start)
end_needle = '})();\n\nfunction setL4View(v) {'
end_idx = html.index(end_needle, start_idx) + len('})();')

old_iife = html[start_idx:end_idx]
assert html.count(old_iife) == 1, f"iife match not unique ({html.count(old_iife)})"

html = html[:start_idx] + NEW_IIFE + html[end_idx:]
print("ok: initCell refactor + vizRegister")

# Update Level 4 section description
old_sd = 'GO Cellular Component compartments — area ∝ mean RNA counts across compartment genes in classical monocyte (Tabula Sapiens).'
new_sd = 'GO Cellular Component compartments — area ∝ RNA of mito-annotated genes per compartment (Tabula Sapiens classical monocyte). In <strong>counted-once</strong> mode, genes annotated to multiple compartments donate RNA/k to each; in <strong>double-counted</strong> mode, full RNA appears in every compartment.'
assert html.count(old_sd) == 1, f"section desc not unique ({html.count(old_sd)})"
html = html.replace(old_sd, new_sd)
print("ok: section description")

open(F, 'w').write(html)
print("wrote", F, len(html), "bytes")
