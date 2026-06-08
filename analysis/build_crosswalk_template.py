"""HTML template for the Reactome <-> MitoCarta crosswalk, rendered as a
SERIATED DIAGONAL heatmap to answer one question: does a 1:1 mapping exist?

Rows/cols are reordered so each Reactome group sits next to its strongest
MitoCarta match. A true bijection would appear as a clean bright diagonal with
darkness everywhere else. Mutual-best-match pairs (the only genuine 1:1
candidates) are outlined; the verdict banner quantifies the result live.
"""

TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Reactome ↔ MitoCarta — Is there a 1:1 mapping?</title>
<style>
  *,*::before,*::after{box-sizing:border-box;margin:0;padding:0;}
  :root{--hero:#d97706;--hero2:#f59e0b;--navy:#0f172a;--muted:#64748b;
    --border:rgba(255,255,255,.10);}
  body{font-family:system-ui,-apple-system,sans-serif;background:var(--navy);
    color:#e2e8f0;min-height:100vh;padding:40px 24px 80px;line-height:1.5;}
  a{color:var(--hero2);}
  .wrap{max-width:1320px;margin:0 auto;}
  .backlink{display:inline-block;margin-bottom:22px;font-size:13px;
    color:#64748b;text-decoration:none;}
  .backlink:hover{color:#94a3b8;}
  .eyebrow{font-size:11px;font-weight:700;letter-spacing:.12em;
    text-transform:uppercase;color:var(--hero2);margin-bottom:12px;}
  h1{font-size:clamp(1.5rem,3.5vw,2.4rem);font-weight:800;color:#fff;
    line-height:1.15;margin-bottom:14px;}
  h1 span{color:var(--hero2);}
  .lede{font-size:14.5px;color:#94a3b8;max-width:840px;}
  .lede b{color:#cbd5e1;}

  .controls{display:flex;flex-wrap:wrap;gap:16px;align-items:center;
    margin:24px 0 6px;}
  .seg{display:flex;border:1px solid var(--border);border-radius:9px;overflow:hidden;}
  .seg button{padding:8px 14px;background:rgba(255,255,255,.04);color:#94a3b8;
    border:none;font-size:12.5px;font-weight:600;cursor:pointer;}
  .seg button+button{border-left:1px solid var(--border);}
  .seg button.on{background:rgba(217,119,6,.18);color:var(--hero2);}
  .seg-label{font-size:11px;letter-spacing:.06em;text-transform:uppercase;
    color:#64748b;margin-right:2px;}
  .legend{display:flex;align-items:center;gap:8px;font-size:11px;color:#94a3b8;
    margin-left:auto;}
  .legbar{width:130px;height:10px;border-radius:6px;
    background:linear-gradient(90deg,#172033,#5b3e0c,#d97706,#fbbf24);}

  .verdict{font-size:13px;color:#cbd5e1;margin:14px 0 18px;padding:13px 16px;
    border-left:3px solid var(--hero);background:rgba(217,119,6,.07);
    border-radius:0 8px 8px 0;}
  .verdict b{color:#fde68a;}
  .verdict .big{font-size:14.5px;font-weight:800;color:#fff;}

  .branches{display:flex;flex-wrap:wrap;gap:6px 14px;margin:0 0 6px;font-size:11px;}
  .branches span{display:inline-flex;align-items:center;gap:6px;color:#94a3b8;}
  .branches i{width:11px;height:11px;border-radius:3px;display:inline-block;}
  .keys{display:flex;gap:18px;font-size:11px;color:#94a3b8;margin:2px 0 12px;}
  .keys b{display:inline-block;width:14px;height:14px;border-radius:3px;
    vertical-align:-3px;margin-right:5px;}

  .scrollx{overflow-x:auto;padding-bottom:8px;}
  .matrix{display:inline-grid;position:relative;}
  .hcell{writing-mode:vertical-rl;transform:rotate(180deg);font-size:10.5px;
    color:#94a3b8;white-space:nowrap;padding:4px 0;cursor:default;
    max-height:175px;overflow:hidden;text-align:right;}
  .hcell.mdiag{color:#fde68a;font-weight:700;}
  .hcell:hover{color:#fde68a;}
  .branchbar{height:5px;border-radius:2px;margin:0 1px;}
  .rlabel{font-size:11.5px;color:#cbd5e1;padding:0 10px 0 4px;
    display:flex;align-items:center;justify-content:flex-end;gap:6px;
    white-space:nowrap;text-align:right;cursor:default;}
  .rlabel.mdiag{color:#fde68a;font-weight:700;}
  .rlabel:hover{color:#fff;}
  .rlabel .rn{font-size:9.5px;color:#64748b;}
  .cell{width:24px;height:24px;border:1px solid rgba(15,23,42,.7);cursor:pointer;
    position:relative;}
  .cell.empty{background:#141d2e;}
  /* diagonal markers */
  .cell.diag{outline:2px solid rgba(148,163,184,.55);outline-offset:-2px;z-index:1;}
  .cell.mbm{outline:2.5px solid var(--hero2);outline-offset:-2px;z-index:2;
    box-shadow:0 0 7px rgba(245,158,11,.6);}

  .tip{position:fixed;z-index:50;pointer-events:none;display:none;
    background:#0b1220;border:1px solid rgba(217,119,6,.5);border-radius:10px;
    padding:10px 13px;font-size:12px;max-width:330px;box-shadow:0 8px 30px rgba(0,0,0,.5);}
  .tip h4{font-size:12.5px;color:#fde68a;margin-bottom:5px;}
  .tip .row{color:#94a3b8;margin:1px 0;}
  .tip .row b{color:#e2e8f0;}
  .tip .tag{display:inline-block;font-size:10px;padding:1px 6px;border-radius:10px;
    background:rgba(245,158,11,.18);color:#fde68a;margin-bottom:5px;}
  .tip .genes{margin-top:7px;font-size:10.5px;color:#cbd5e1;line-height:1.5;
    border-top:1px solid var(--border);padding-top:6px;}
  .hint{font-size:11.5px;color:#475569;margin-top:16px;max-width:840px;}
</style>
</head>
<body>
<div class="wrap">
  <a class="backlink" href="database_lenses.html">← Database Lenses</a>
  <div class="eyebrow">ECS 163 · Companion view</div>
  <h1>Is there a <span>1:1 mapping</span> between Reactome and MitoCarta?</h1>
  <p class="lede">
    Each <b>Reactome top group</b> and each <b>MitoCarta level-2 category</b> is a
    set of genes (shared universe: <b id="uni"></b> Tabula Sapiens mito genes). The
    matrix below is <b>seriated</b> — rows and columns reordered so every Reactome
    group sits on the diagonal next to its strongest match. <b>If a 1:1 mapping
    existed, you'd see a single clean bright diagonal and darkness everywhere
    else.</b> You don't — and the verdict box says why.
  </p>

  <div class="controls">
    <span class="seg-label">Match strength</span>
    <div class="seg" id="metric">
      <button data-m="j" class="on">Jaccard (equivalence)</button>
      <button data-m="o">Overlap coef. (containment)</button>
      <button data-m="n">Shared count</button>
    </div>
    <div class="legend"><span id="lglo">0</span><span class="legbar"></span><span id="lghi">1</span></div>
  </div>

  <div class="verdict" id="verdict"></div>

  <div class="keys">
    <span><b style="outline:2.5px solid #f59e0b;outline-offset:-2px;background:#5b3e0c"></b>mutual best match (1:1 candidate)</span>
    <span><b style="outline:2px solid rgba(148,163,184,.55);outline-offset:-2px;background:#2a3550"></b>diagonal (best match, one-sided)</span>
  </div>
  <div class="branches" id="branches"></div>

  <div class="scrollx"><div class="matrix" id="matrix"></div></div>
  <p class="hint">Hover any cell for its shared genes. <b>Jaccard</b> = shared ÷ union (high ⇒ the two categories are the *same* set ⇒ a real 1:1). <b>Overlap coef.</b> = shared ÷ smaller set (high ⇒ one *contains* the other ⇒ hierarchy, not 1:1). Switching to overlap-coef brightens the diagonal precisely because the relationship is containment, not equivalence.</p>
</div>
<div class="tip" id="tip"></div>

<script>
const DATA = /*__DATA__*/;
const R = DATA.react_rows, C = DATA.mito_cols, CELLS = DATA.cells;
document.getElementById('uni').textContent = DATA.universe;

const BR = [...new Set(C.map(c=>c.branch))];
const PAL = ['#d97706','#0ea5e9','#a855f7','#10b981','#ef4444','#eab308','#ec4899'];
const brColor = b => PAL[BR.indexOf(b)%PAL.length];

const byKey = {};
CELLS.forEach(x=>byKey[x.r+'_'+x.c]=x);

let metric='j';
const maxN = Math.max(...CELLS.map(x=>x.n));
function strength(x){ return metric==='n'? x.n/maxN : x[metric]; }
function color(v){
  if(v==null) return null;
  const stops=[[23,32,51],[91,62,12],[217,119,6],[251,191,36]];
  const x=Math.max(0,Math.min(1,v))*(stops.length-1);
  const i=Math.floor(x),f=x-i,a=stops[i],b=stops[Math.min(i+1,stops.length-1)];
  const L=(p,q)=>Math.round(p+(q-p)*f);
  return `rgb(${L(a[0],b[0])},${L(a[1],b[1])},${L(a[2],b[2])})`;
}

// ---- seriation: order rows/cols so best matches fall on the diagonal ----
function seriate(){
  const rowBest={}, colBest={};
  CELLS.forEach(x=>{
    const s=strength(x);
    if(!(x.r in rowBest)||s>rowBest[x.r].s) rowBest[x.r]={c:x.c,s};
    if(!(x.c in colBest)||s>colBest[x.c].s) colBest[x.c]={r:x.r,s};
  });
  const mbmRows=new Set();
  R.forEach((_,r)=>{ const rb=rowBest[r]; if(rb && colBest[rb.c] && colBest[rb.c].r===r) mbmRows.add(r); });

  // greedy bipartite matching, MBM pairs prioritised, then by strength
  const sorted=[...CELLS].sort((a,b)=>{
    const am=(mbmRows.has(a.r)&&rowBest[a.r].c===a.c)?1:0;
    const bm=(mbmRows.has(b.r)&&rowBest[b.r].c===b.c)?1:0;
    if(am!==bm) return bm-am;
    return strength(b)-strength(a);
  });
  const usedR=new Set(), usedC=new Set(), assign={};
  sorted.forEach(x=>{ if(!usedR.has(x.r)&&!usedC.has(x.c)){ assign[x.r]=x.c; usedR.add(x.r); usedC.add(x.c);} });

  const assignedRows=Object.keys(assign).map(Number)
    .sort((a,b)=>strength(byKey[b+'_'+assign[b]])-strength(byKey[a+'_'+assign[a]]));
  const rowOrder=[], colOrder=[];
  assignedRows.forEach(r=>{ rowOrder.push(r); colOrder.push(assign[r]); });
  R.forEach((_,r)=>{ if(!(r in assign)) rowOrder.push(r); });
  const leftover=[]; C.forEach((_,c)=>{ if(!usedC.has(c)) leftover.push(c); });
  leftover.sort((a,b)=> C[a].branch.localeCompare(C[b].branch) || C[b].n-C[a].n);
  leftover.forEach(c=>colOrder.push(c));

  return {rowOrder, colOrder, assign, mbmRows, nDiag:assignedRows.length};
}

const NC=C.length;
const mat=document.getElementById('matrix');

function build(){
  const {rowOrder, colOrder, assign, mbmRows, nDiag}=seriate();
  const colPos={}; colOrder.forEach((c,i)=>colPos[c]=i);

  mat.style.gridTemplateColumns = `minmax(150px,250px) repeat(${NC},24px)`;
  let html='';
  // branch bar row
  html+='<div></div>';
  colOrder.forEach(c=>{ html+=`<div class="branchbar" style="background:${brColor(C[c].branch)}" title="${C[c].branch}"></div>`; });
  // header labels
  html+='<div></div>';
  colOrder.forEach((c,jpos)=>{
    const isDiag = jpos<nDiag && colOrder[jpos]===assign[rowOrder[jpos]];
    html+=`<div class="hcell ${isDiag?'mdiag':''}" title="${C[c].branch} > ${C[c].name.split(' > ').pop()} (${C[c].n} genes)">${C[c].name.split(' > ').pop()} · ${C[c].n}</div>`;
  });
  // body
  rowOrder.forEach((r,i)=>{
    const diagOnRow = i<nDiag;
    html+=`<div class="rlabel ${diagOnRow&&mbmRows.has(r)?'mdiag':''}" title="${R[r].name} (${R[r].n} genes)">${R[r].name}<span class="rn">${R[r].n}</span></div>`;
    colOrder.forEach((c,jpos)=>{
      const cell=byKey[r+'_'+c];
      if(cell==null){ html+=`<div class="cell empty"></div>`; return; }
      const isDiagCell = (i<nDiag && assign[r]===c && jpos===i);
      let cls='cell';
      if(isDiagCell) cls += mbmRows.has(r)? ' mbm':' diag';
      html+=`<div class="${cls}" data-k="${r}_${c}" style="background:${color(strength(cell))}"></div>`;
    });
  });
  mat.innerHTML=html;

  // ---- verdict ----
  let nMBM=0, maxJ=0, maxJpair='';
  rowOrder.slice(0,nDiag).forEach(r=>{
    if(mbmRows.has(r)) nMBM++;
    const cell=byKey[r+'_'+assign[r]];
    if(cell && cell.j>maxJ){ maxJ=cell.j; maxJpair=`${R[r].name} ↔ ${C[assign[r]].name}`; }
  });
  // count "streaks": rows whose mass is spread across many columns (>=0.5 of best)
  let spread=0;
  R.forEach((_,r)=>{
    const mine=CELLS.filter(x=>x.r===r);
    if(!mine.length) return;
    const best=Math.max(...mine.map(strength));
    if(mine.filter(x=>strength(x)>=0.5*best && strength(x)>0).length>=4) spread++;
  });
  const verdict=document.getElementById('verdict');
  if(metric==='o'){
    verdict.innerHTML=`<span class="big">Containment, not a mapping.</span> On overlap-coefficient the diagonal lights up — but that just means small MitoCarta categories are <i>subsets of</i> big Reactome groups (e.g. Complex II ⊂ Metabolism). Subset ≠ equivalence, so this brightness is <b>hierarchy, not a 1:1 map</b>. Switch to Jaccard to see the real picture.`;
  } else if(metric==='n'){
    verdict.innerHTML=`<span class="big">Raw counts favour the biggest sets.</span> Shared-count just tracks category size, not correspondence. Use Jaccard to judge a 1:1 mapping.`;
  } else {
    verdict.innerHTML=`<span class="big">Verdict: no 1:1 mapping exists.</span> Reordered for the best possible diagonal, only <b>${nMBM}</b> of ${R.length} Reactome groups have a <b>mutual</b> best match (amber) — and the single strongest equivalence reaches just Jaccard <b>${maxJ.toFixed(2)}</b> (${maxJpair}), so even the "best" pair is far from being the same set. Meanwhile <b>${spread}</b> Reactome groups spread their genes across ≥4 MitoCarta categories (bright off-diagonal streaks). And with <b>${R.length}</b> Reactome groups vs <b>${C.length}</b> MitoCarta categories, a complete bijection is impossible by cardinality alone. The relationship is <b>many-to-many containment</b>, not one-to-one.`;
  }
}

document.getElementById('branches').innerHTML =
  BR.map(b=>`<span><i style="background:${brColor(b)}"></i>${b}</span>`).join('');

document.querySelectorAll('#metric button').forEach(b=>{
  b.onclick=()=>{
    document.querySelectorAll('#metric button').forEach(x=>x.classList.remove('on'));
    b.classList.add('on'); metric=b.dataset.m;
    document.getElementById('lghi').textContent = metric==='n'? maxN : '1';
    build();
  };
});
build();

// tooltip
const tip=document.getElementById('tip');
mat.addEventListener('mousemove',e=>{
  const t=e.target;
  if(!t.classList.contains('cell')||t.classList.contains('empty')){ tip.style.display='none'; return; }
  const [ri,ci]=t.dataset.k.split('_').map(Number);
  const cell=byKey[t.dataset.k];
  const tag = t.classList.contains('mbm')? '<div class="tag">mutual best match · 1:1 candidate</div>'
            : t.classList.contains('diag')? '<div class="tag">diagonal · best match (one-sided)</div>' : '';
  tip.innerHTML=`${tag}<h4>${R[ri].name} &nbsp;×&nbsp; ${C[ci].name}</h4>`+
    `<div class="row">shared genes: <b>${cell.n}</b></div>`+
    `<div class="row">Jaccard: <b>${cell.j}</b> &nbsp; overlap coef.: <b>${cell.o}</b></div>`+
    `<div class="genes">${cell.g.join(', ')}${cell.n>cell.g.length?' …':''}</div>`;
  tip.style.display='block';
  const pad=14; let x=e.clientX+pad, y=e.clientY+pad;
  const r=tip.getBoundingClientRect();
  if(x+r.width>innerWidth) x=e.clientX-r.width-pad;
  if(y+r.height>innerHeight) y=e.clientY-r.height-pad;
  tip.style.left=x+'px'; tip.style.top=y+'px';
});
mat.addEventListener('mouseleave',()=>tip.style.display='none');
</script>
</body>
</html>"""
