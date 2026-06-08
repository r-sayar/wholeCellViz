#!/usr/bin/env python3
"""
Build results/mito_genome_landscape.html.

The ~1.1k Tabula Sapiens mitochondrial genes laid out on the human genome
(banded ideogram, Level-4 style), each gene a dot at its cytoband:
  - color encodes mean Tabula Sapiens expression (log-scaled); 0-expression hidden
  - genes carry a near-disjoint PRIMARY organelle category (most-specific GO-Slim
    Cellular Component term) so you can filter / recolor by location

Inputs (all in data/, built by sibling prep scripts):
  tabula_sapiens_mito_expr.tsv, gene_locus.tsv, chrom_sizes.tsv, go_gene_primary.tsv
"""
import csv, json, math, os, statistics
from collections import defaultdict, Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT  = os.path.join(ROOT, "results", "mito_genome_landscape.html")

TEMPLATE = r"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Mitochondrial genes across the genome</title>
<script src="https://cdn.jsdelivr.net/npm/d3@7/dist/d3.min.js"></script>
<style>
  :root{--bg:#0b1120;--panel:#0f172a;--line:rgba(255,255,255,.08);--ink:#e2e8f0;--mut:#94a3b8;--amber:#f59e0b}
  *{box-sizing:border-box}
  body{margin:0;background:var(--bg);color:var(--ink);
    font:14px/1.5 ui-sans-serif,system-ui,-apple-system,Segoe UI,Roboto,sans-serif}
  .wrap{max-width:1180px;margin:0 auto;padding:34px 30px 80px}
  .backlink{color:var(--mut);text-decoration:none;font-size:13px}
  .backlink:hover{color:var(--ink)}
  .eyebrow{margin-top:18px;letter-spacing:.16em;text-transform:uppercase;font-size:11px;color:var(--mut)}
  h1{font-size:34px;margin:.18em 0 .35em;font-weight:800;letter-spacing:-.5px}
  h1 span{color:var(--amber)}
  .lede{color:#cbd5e1;max-width:760px}
  .stats{display:flex;gap:34px;margin:22px 0 6px;flex-wrap:wrap}
  .stat .num{font-size:30px;font-weight:800}
  .stat .num.amber{color:var(--amber)}
  .stat .lbl{font-size:11px;letter-spacing:.05em;text-transform:uppercase;color:var(--mut)}
  .controls{display:flex;align-items:center;gap:16px;flex-wrap:wrap;margin:18px 0 6px;
    padding:14px 16px;background:var(--panel);border:1px solid var(--line);border-radius:12px}
  .seg{display:inline-flex;border:1px solid var(--line);border-radius:8px;overflow:hidden}
  .seg button{background:transparent;color:var(--mut);border:0;padding:6px 13px;font-size:12.5px;cursor:pointer}
  .seg button.on{background:var(--amber);color:#1e293b;font-weight:700}
  .ctl-lbl{font-size:11px;letter-spacing:.05em;text-transform:uppercase;color:var(--mut)}
  .legbar{display:inline-block;width:120px;height:10px;border-radius:5px;vertical-align:middle;
    background:linear-gradient(90deg,#1f2937,#7c5410,#d97706,#fbbf24)}
  .legend{display:flex;flex-wrap:wrap;gap:7px;margin:14px 0 4px}
  .lchip{display:inline-flex;align-items:center;gap:6px;padding:4px 10px;border-radius:999px;cursor:pointer;
    background:#111a2e;border:1px solid var(--line);font-size:12px;color:#cbd5e1;user-select:none}
  .lchip .sw{width:10px;height:10px;border-radius:3px}
  .lchip.off{opacity:.32}
  .lchip .n{color:var(--mut);font-size:11px}
  #chart{margin-top:8px}
  .chrlab{fill:#cbd5e1;font-size:12px;font-weight:600}
  .track{fill:#162033;stroke:var(--line)}
  .cent{fill:#475569}
  .gene{stroke:#0b1120;stroke-width:.5;cursor:pointer}
  .gene.dim{opacity:.06}
  .tip{position:fixed;pointer-events:none;z-index:20;background:#0b1120ee;border:1px solid var(--line);
    border-radius:8px;padding:8px 10px;font-size:12px;opacity:0;transition:opacity .08s;max-width:240px}
  .tip b{color:var(--amber)}
  .tip .row{color:var(--mut)}
  .note{color:var(--mut);font-size:12.5px;margin-top:22px;max-width:780px}
  a.fwd{color:var(--amber)}
</style></head>
<body>
<div class="wrap">
  <a class="backlink" href="index.html">&larr; Pathway Atlas home</a>
  <div class="eyebrow">ECS 163 &middot; Companion view</div>
  <h1>Mitochondrial genes <span>across the genome</span></h1>
  <p class="lede">Every Tabula Sapiens mitochondrial gene placed at its chromosomal band.
    Color encodes mean expression across 17 cell types (log-scaled); genes with
    <b>zero</b> detected expression are hidden. Each gene also carries a
    <b>near-disjoint primary organelle</b> (its most-specific GO-Slim location) &mdash;
    use the legend to filter. Note the 13 genes on <b>MT</b>: the OXPHOS subunits
    encoded by the mitochondrial genome itself.</p>

  <div class="stats">
    <div class="stat"><div class="num" id="s-total">0</div><div class="lbl">mito genes on the genome</div></div>
    <div class="stat"><div class="num amber" id="s-expr">0</div><div class="lbl">expressed &middot; shown</div></div>
    <div class="stat"><div class="num" id="s-hidden">0</div><div class="lbl">zero expression &middot; hidden</div></div>
    <div class="stat"><div class="num" id="s-cats">0</div><div class="lbl">organelle categories</div></div>
  </div>

  <div class="controls">
    <span class="ctl-lbl">Color by</span>
    <span class="seg" id="seg">
      <button data-m="expr" class="on">Expression</button>
      <button data-m="cat">Organelle</button>
    </span>
    <span id="legbar-wrap"><span class="ctl-lbl">low</span> <span class="legbar"></span> <span class="ctl-lbl">high</span></span>
    <span style="margin-left:auto"><button class="seg" id="reset" style="padding:6px 13px;color:var(--mut);background:transparent;border:1px solid var(--line);border-radius:8px;cursor:pointer">Reset filters</button></span>
  </div>

  <div class="legend" id="legend"></div>
  <div id="chart"></div>
  <div class="note">Loci from NCBI <i>gene_info</i> (cytoband) &middot; band coordinates from UCSC hg38
    cytoBand &middot; expression from Tabula Sapiens &middot; organelle = most-specific GO-Slim Generic
    Cellular Component term (map2slim over go-basic.obo + NCBI gene2go).</div>
  <p class="note">Companion to the <a class="fwd" href="database_lenses.html">Database Lenses &rarr;</a></p>
</div>
<div class="tip" id="tip"></div>

<script>
const DATA = /*__DATA__*/;
const tip = document.getElementById('tip');

// ---- expression color scale (navy -> amber), matches Database Lenses ----
function lerp(a,b,t){return a+(b-a)*t;}
function exprColor(v){
  const s=[[31,41,55],[124,84,16],[217,119,6],[251,191,36]];
  const x=Math.max(0,Math.min(1,v))*(s.length-1), i=Math.floor(x), f=x-i,
        a=s[i], b=s[Math.min(i+1,s.length-1)];
  return `rgb(${Math.round(lerp(a[0],b[0],f))},${Math.round(lerp(a[1],b[1],f))},${Math.round(lerp(a[2],b[2],f))})`;
}
// ---- categorical palette for organelles ----
const PAL = d3.schemeTableau10.concat(d3.schemeSet3, d3.schemePaired);
const catColor = d3.scaleOrdinal().domain(DATA.categories).range(PAL);

// ---- only expressed genes are shown ----
const shown = DATA.genes.filter(g=>g.e>0);
document.getElementById('s-total').textContent  = DATA.n_total.toLocaleString();
document.getElementById('s-expr').textContent   = DATA.n_expr.toLocaleString();
document.getElementById('s-hidden').textContent = (DATA.n_total-DATA.n_expr).toLocaleString();
document.getElementById('s-cats').textContent   = DATA.categories.length;

let mode='expr';
const active=new Set(DATA.categories);   // which organelles are visible

// ---- legend ----
const legend=d3.select('#legend');
DATA.categories.forEach(c=>{
  const chip=legend.append('div').attr('class','lchip').attr('data-c',c)
    .on('click',()=>{
      if(active.has(c) && active.size===DATA.categories.length){ active.clear(); active.add(c); }
      else if(active.has(c)){ active.delete(c); }
      else { active.add(c); }
      if(active.size===0) DATA.categories.forEach(x=>active.add(x));
      syncLegend(); draw();
    });
  chip.append('span').attr('class','sw').style('background',catColor(c));
  chip.append('span').text(c);
  chip.append('span').attr('class','n').text(DATA.catCounts[c]);
});
function syncLegend(){
  const all=active.size===DATA.categories.length;
  legend.selectAll('.lchip').classed('off',function(){
    return !all && !active.has(this.getAttribute('data-c'));
  });
}
document.getElementById('reset').onclick=()=>{ DATA.categories.forEach(c=>active.add(c)); syncLegend(); draw(); };
d3.select('#seg').selectAll('button').on('click',function(){
  mode=this.getAttribute('data-m');
  d3.select('#seg').selectAll('button').classed('on',false);
  d3.select(this).classed('on',true);
  document.getElementById('legbar-wrap').style.visibility = mode==='expr'?'visible':'hidden';
  draw();
});

// ---- layout ----
const order=DATA.chroms.map(c=>c.chr);
const maxMb=d3.max(DATA.chroms,c=>c.mb);
const M={l:54,r:20,t:10,b:10}, rowH=26, trackH=13, W=1100;
const x=d3.scaleLinear().domain([0,maxMb]).range([0, W-M.l-M.r]);
const MT_W=150;  // mtDNA is ~16.6kb; give it a readable mini-track

// precompute pixel x within track for each shown gene
const byChr=d3.group(shown,g=>g.chr);
shown.forEach(g=>{ g._px = g.chr==='MT' ? null : x(g.mb); });
byChr.forEach((arr,ch)=>{
  if(ch==='MT'){ const n=arr.length; arr.sort((a,b)=>d3.ascending(a.sym,b.sym))
    .forEach((g,i)=>g._px = (n<=1?MT_W/2:(i/(n-1))*MT_W)); }
});

const H=M.t+M.b+order.length*rowH;
const svg=d3.select('#chart').append('svg').attr('width',W).attr('height',H)
  .attr('viewBox',`0 0 ${W} ${H}`).style('max-width','100%').style('height','auto');
const g=svg.append('g').attr('transform',`translate(${M.l},${M.t})`);

// rows: label + track
const rows=g.selectAll('.row').data(DATA.chroms).join('g')
  .attr('class','row').attr('transform',(d,i)=>`translate(0,${i*rowH})`);
rows.append('text').attr('class','chrlab').attr('x',-10).attr('y',trackH/2+1)
  .attr('text-anchor','end').attr('dominant-baseline','middle')
  .text(d=>d.chr==='MT'?'MT':d.chr);
rows.append('rect').attr('class','track').attr('x',0).attr('y',0)
  .attr('width',d=>d.chr==='MT'?MT_W:Math.max(x(d.mb),2)).attr('height',trackH).attr('rx',6);

// gene dots (jittered vertically within the track)
function jitter(sym){ let h=0; for(const c of sym) h=(h*31+c.charCodeAt(0))>>>0; return (h%1000)/1000; }
const dots=g.append('g').selectAll('circle').data(shown).join('circle')
  .attr('class','gene')
  .attr('cx',d=>d._px)
  .attr('cy',d=>order.indexOf(d.chr)*rowH + 2.2 + jitter(d.sym)*(trackH-4.4))
  .attr('r',3)
  .on('mousemove',(e,d)=>{
    tip.style.opacity=1; tip.style.left=(e.clientX+14)+'px'; tip.style.top=(e.clientY+12)+'px';
    tip.innerHTML=`<b>${d.sym}</b> &nbsp;<span class="row">chr${d.chr}${d.band?' '+d.band:''}</span>`+
      `<br><span class="row">expression:</span> ${d.raw} (mean/17 types)`+
      `<br><span class="row">organelle:</span> ${d.cat}`;
  })
  .on('mouseleave',()=>tip.style.opacity=0);

function draw(){
  const all=active.size===DATA.categories.length;
  dots.attr('fill',d=>mode==='expr'?exprColor(d.e):catColor(d.cat))
      .classed('dim',d=>!all && !active.has(d.cat))
      .attr('r',d=>(!all && active.has(d.cat))?3.8:3);
}
syncLegend(); draw();
</script>
</body></html>
"""

# ---- expression: mean across cell types, log-normalized ----
mean = {}
with open(os.path.join(DATA, "tabula_sapiens_mito_expr.tsv")) as fh:
    r = csv.reader(fh, delimiter="\t"); next(r)
    for row in r:
        if row and row[0]:
            mean[row[0]] = statistics.fmean(float(x) for x in row[1:])
mx = max(mean.values()) if mean else 1.0
def norm(g):
    v = mean.get(g, 0.0)
    return round(math.log1p(v) / math.log1p(mx), 4) if v > 0 else 0.0

# ---- primary CC (organelle) category per gene ----
cc_primary = {}
with open(os.path.join(DATA, "go_gene_primary.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:
        if row["aspect"] == "CC":
            cc_primary[row["symbol"]] = row["name"]

# ---- loci ----
genes = []
with open(os.path.join(DATA, "gene_locus.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:
        g = row["symbol"]
        genes.append({
            "sym": g, "chr": row["chr"], "band": row["band"],
            "mb": float(row["mb"]),
            "e": norm(g), "raw": round(mean.get(g, 0.0), 3),
            "cat": cc_primary.get(g, "unannotated"),
        })

# ---- chromosomes ----
chroms = []
with open(os.path.join(DATA, "chrom_sizes.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:
        chroms.append({"chr": row["chr"], "mb": float(row["mb"])})
present = {g["chr"] for g in genes}
chroms = [c for c in chroms if c["chr"] in present]   # drop empty (e.g. Y)

# ---- category order (by gene count desc) ----
cat_counts = Counter(g["cat"] for g in genes)
categories = [c for c, _ in cat_counts.most_common()]

n_total = len(genes)
n_expr  = sum(1 for g in genes if g["e"] > 0)
payload = {"chroms": chroms, "genes": genes, "categories": categories,
           "catCounts": dict(cat_counts),
           "n_total": n_total, "n_expr": n_expr}

print(f"genes placed: {n_total} | expressed (>0): {n_expr} | "
      f"hidden zero: {n_total - n_expr}")
print(f"chromosomes drawn: {len(chroms)} | organelle categories: {len(categories)}")

html = TEMPLATE.replace("/*__DATA__*/", json.dumps(payload, separators=(",", ":")))
with open(OUT, "w") as fh:
    fh.write(html)
print("wrote", OUT, f"({os.path.getsize(OUT)//1024} KB)")
