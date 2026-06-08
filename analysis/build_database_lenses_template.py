"""HTML template for the Database Lenses page. render(payload, counts) -> str."""
import json


def render(payload, counts):
    data_json = json.dumps(payload, separators=(",", ":"))
    return TEMPLATE.format(**counts).replace("/*__DATA__*/", data_json)


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Database Lenses — Same Data, Many Vocabularies</title>
<style>
  *, *::before, *::after {{ box-sizing: border-box; margin: 0; padding: 0; }}
  :root {{
    --hero:#d97706; --hero2:#f59e0b; --navy:#0f172a; --navy2:#1e293b;
    --navy3:#334155; --muted:#64748b; --border:rgba(255,255,255,.10); --white:#fff;
  }}
  body {{
    font-family: system-ui,-apple-system,sans-serif; background:var(--navy);
    color:#e2e8f0; min-height:100vh; padding:40px 24px 80px; line-height:1.5;
  }}
  a {{ color:var(--hero2); }}
  .wrap {{ max-width:1180px; margin:0 auto; }}

  .eyebrow {{ font-size:11px; font-weight:700; letter-spacing:.12em;
    text-transform:uppercase; color:var(--hero2); margin-bottom:12px; }}
  h1 {{ font-size:clamp(1.5rem,3.5vw,2.4rem); font-weight:800; color:#fff;
    line-height:1.15; margin-bottom:14px; }}
  h1 span {{ color:var(--hero2); }}
  .lede {{ font-size:14.5px; color:#94a3b8; max-width:760px; }}
  .backlink {{ display:inline-block; margin-bottom:22px; font-size:13px;
    color:#64748b; text-decoration:none; }}
  .backlink:hover {{ color:#94a3b8; }}

  /* shared-input strip */
  .shared {{ display:flex; flex-wrap:wrap; gap:18px; align-items:center;
    background:rgba(255,255,255,.04); border:1px solid var(--border);
    border-radius:14px; padding:16px 22px; margin:26px 0 8px; }}
  .shared .blk {{ display:flex; flex-direction:column; gap:2px; }}
  .shared .num {{ font-size:22px; font-weight:800; color:#fff; }}
  .shared .lbl {{ font-size:11px; letter-spacing:.06em; text-transform:uppercase;
    color:#64748b; }}
  .shared .arrow {{ font-size:20px; color:var(--hero2); }}
  .legend {{ display:flex; align-items:center; gap:10px; margin-left:auto;
    font-size:11px; color:#94a3b8; }}
  .legbar {{ width:120px; height:10px; border-radius:6px;
    background:linear-gradient(90deg,#1e293b,#7c5410,#d97706,#fbbf24); }}

  .note-prov {{ font-size:12px; color:#64748b; margin:10px 2px 4px; }}

  /* tabs */
  .tabs {{ display:flex; flex-wrap:wrap; gap:8px; margin:24px 0 6px; }}
  .tab {{ padding:9px 16px; border-radius:10px; border:1px solid var(--border);
    background:rgba(255,255,255,.04); color:#94a3b8; font-size:13px;
    font-weight:600; cursor:pointer; transition:.15s; display:flex;
    align-items:center; gap:8px; }}
  .tab:hover {{ background:rgba(255,255,255,.08); color:#e2e8f0; }}
  .tab.active {{ background:rgba(217,119,6,.16); border-color:rgba(217,119,6,.5);
    color:var(--hero2); }}
  .tab .cnt {{ font-size:11px; padding:1px 7px; border-radius:20px;
    background:rgba(255,255,255,.08); color:#cbd5e1; font-weight:700; }}
  .tab.active .cnt {{ background:rgba(217,119,6,.25); color:#fde68a; }}

  /* panel */
  .panel {{ background:rgba(255,255,255,.03); border:1px solid var(--border);
    border-radius:16px; padding:24px 26px; margin-top:14px; }}
  .panel-head {{ display:flex; flex-wrap:wrap; align-items:baseline; gap:12px;
    margin-bottom:6px; }}
  .panel-head h2 {{ font-size:19px; color:#f1f5f9; font-weight:700; }}
  .panel-head .unit {{ font-size:12px; color:var(--hero2); font-weight:600; }}
  .reading {{ font-size:13px; color:#94a3b8; margin:8px 0 20px;
    padding:10px 14px; border-left:3px solid rgba(217,119,6,.5);
    background:rgba(217,119,6,.05); border-radius:0 8px 8px 0; }}
  .reading b {{ color:#cbd5e1; }}

  /* gene chips */
  .chip {{ display:inline-flex; align-items:center; font-size:11px;
    padding:2px 7px; margin:2px; border-radius:6px; color:#0f172a;
    font-weight:600; cursor:default; border:1px solid rgba(0,0,0,.15); }}
  .chips {{ margin-top:4px; }}

  /* generic unit card */
  .ucard {{ background:rgba(255,255,255,.035); border:1px solid var(--border);
    border-radius:10px; padding:12px 14px; margin-bottom:10px; }}
  .ucard .uname {{ font-size:13px; font-weight:700; color:#e2e8f0;
    margin-bottom:4px; }}
  .ucard .umeta {{ font-size:11px; color:#64748b; }}

  .cols {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(290px,1fr));
    gap:16px; }}
  .col h3 {{ font-size:12px; letter-spacing:.06em; text-transform:uppercase;
    color:#94a3b8; margin-bottom:10px; padding-bottom:6px;
    border-bottom:1px solid var(--border); }}

  /* mitocarta / reactome tree */
  details {{ margin:2px 0; }}
  summary {{ cursor:pointer; list-style:none; padding:5px 8px; border-radius:7px;
    font-size:13px; color:#cbd5e1; user-select:none; }}
  summary::-webkit-details-marker {{ display:none; }}
  summary:hover {{ background:rgba(255,255,255,.05); }}
  summary .tw {{ display:inline-block; width:12px; color:#64748b; }}
  summary .nm {{ font-weight:600; }}
  summary .ct {{ font-size:10.5px; color:#64748b; margin-left:6px; }}
  .tree {{ margin-left:14px; border-left:1px solid rgba(255,255,255,.07);
    padding-left:8px; }}
  .leafgenes {{ margin:2px 0 6px 22px; }}

  .flat-big {{ text-align:center; padding:26px; }}
  .flat-big .setname {{ font-size:15px; font-weight:800; color:var(--hero2);
    letter-spacing:.02em; margin-bottom:14px; }}

  .hint {{ font-size:11.5px; color:#475569; margin-top:18px; }}
</style>
</head>
<body>
<div class="wrap">
  <a class="backlink" href="index.html">← Pathway Atlas home</a>
  <div class="eyebrow">ECS 163 · Companion view</div>
  <h1>Same data, <span>many vocabularies</span></h1>
  <p class="lede">
    The <b>identical</b> Tabula Sapiens mitochondrial gene set, re-organized through
    each major pathway database's lens. Watch the <i>structure</i> change — deep
    nesting vs. flat sets vs. a multi-parent DAG — even though the underlying genes
    and their expression never move. This is why no single database "dominates":
    each imposes a different shape on the same biology.
  </p>

  <div class="shared">
    <div class="blk"><span class="num">{mito_in_ts}</span><span class="lbl">mito genes · Tabula Sapiens</span></div>
    <span class="arrow">→</span>
    <div class="blk"><span class="num">{backbone_n}</span><span class="lbl">shared OXPHOS+TCA backbone</span></div>
    <span class="arrow">→</span>
    <div class="blk"><span class="num">8</span><span class="lbl">database lenses</span></div>
    <div class="legend">
      <span>low</span><span class="legbar"></span><span>high expr</span>
    </div>
  </div>
  <p class="note-prov">
    Chip color = mean Tabula Sapiens expression (log-scaled) across 17 cell types.
    <b>Reactome</b>, <b>MitoCarta</b>, <b>KEGG</b> &amp; <b>MSigDB Hallmark</b> lenses use
    the full real gene mappings (KEGG via its REST API; Hallmark via the MSigDB
    GMT). The <b>GO</b> lens uses real GO-Slim Generic (map2slim over go-basic.obo
    + NCBI gene2go) across the full mito gene set. Only the small <b>WikiPathways</b>
    lens places the shared OXPHOS+TCA backbone into its published vocabulary.
  </p>

  <div class="tabs" id="tabs"></div>
  <div class="panel" id="panel"></div>
  <p class="hint">Tip: in the Reactome, MitoCarta and KEGG lenses, click a row to expand its nested children.</p>
  <p class="note-prov" style="margin-top:18px">
    Next: can these vocabularies be mapped onto each other? See the
    <a href="database_crosswalk.html">Reactome ↔ MitoCarta gene-overlap crosswalk →</a>
  </p>
</div>

<script>
const DATA = /*__DATA__*/;

// ---- shared color scale (matches the legend gradient) ----
function lerp(a,b,t){{return a+(b-a)*t;}}
function exprColor(v){{
  if(v==null) return '#334155';
  // navy -> brown -> amber -> bright
  const stops=[[30,41,59],[124,84,16],[217,119,6],[251,191,36]];
  const x=Math.max(0,Math.min(1,v))*(stops.length-1);
  const i=Math.floor(x), f=x-i, a=stops[i], b=stops[Math.min(i+1,stops.length-1)];
  return `rgb(${{Math.round(lerp(a[0],b[0],f))}},${{Math.round(lerp(a[1],b[1],f))}},${{Math.round(lerp(a[2],b[2],f))}})`;
}}
function exprTint(v){{   // subtle row background + solid left border for summaries
  if(v==null) return {{bg:'transparent', bd:'rgba(255,255,255,.10)'}};
  const c=exprColor(v);
  return {{bg:c.replace('rgb(','rgba(').replace(')',',.22)'), bd:c}};
}}
function chip(g){{
  const v=DATA.expr[g];
  const tc=DATA.top_cell[g];
  const tip = tc ? `${{g}} · peak in ${{tc}}` : g;
  return `<span class="chip" style="background:${{exprColor(v)}}" title="${{tip}}">${{g}}</span>`;
}}
function chips(genes){{
  if(!genes||!genes.length) return '<span class="umeta">— no backbone genes —</span>';
  return '<div class="chips">'+genes.map(chip).join('')+'</div>';
}}

// ---- lens definitions ----
const LENSES = [
  {{id:'reactome', name:'Reactome', cnt:'{reactome_top} top', unit:'Pathway (→ Reaction) · nested hierarchy',
    reading:'<b>Deepest nesting.</b> {reactome_top} top groups fan out into {reactome_leaves} leaf pathways. Full-sentence process names; you drill down for resolution. Every group, sub-group and pathway row is <b>heat-tinted by the mean Tabula Sapiens expression</b> of its member genes, so the tree reads as a heatmap even collapsed. Each leaf also shows a <b>mito-specificity bar</b> (mito genes ÷ total pathway genes): a long warm bar = a <b>core</b> mito pathway (e.g. <i>Complex I biogenesis</i>, 68/68); a tiny grey bar = a <b>shared</b> pathway where a few multifunctional mito genes leak into a large non-mito set (e.g. <i>Muscle contraction</i>, <i>Death Receptor Signaling</i>).'}},
  {{id:'mitocarta', name:'MitoCarta', cnt:'{mito_top} branches', unit:'MitoPathway · `>`-delimited tree',
    reading:'<b>Terse, complex-by-complex, mito-only.</b> Only {mito_top} top branches. Narrow scope but high precision — this is the ground-truth localization. Branch rows are <b>heat-tinted by mean expression</b> of their descendants; expand any branch to see individual genes colored by expression.'}},
  {{id:'go', name:'Gene Ontology', cnt:'{go_terms} categories', unit:'GO-Slim Generic · high-level, 3 aspects',
    reading:'<b>Real GO-Slim Generic.</b> {go_genes} of our mito genes roll up (map2slim, via go-basic.obo + NCBI gene2go) into {go_terms} high-level GO-Slim categories — the GO Consortium broad-coverage slim — split across <i>location</i> (CC), <i>process</i> (BP) and <i>function</i> (MF). A gene can sit under several categories at once (the DAG), so this is the <b>exhaustive high-level</b> view, not the OXPHOS/TCA backbone. Cards heat-tinted by mean expression.'}},
  {{id:'kegg', name:'KEGG', cnt:'{kegg_pathways} maps', unit:'Pathway map (+ Module) · BRITE categories',
    reading:'<b>Real KEGG annotations.</b> {kegg_genes} of our mito genes map into {kegg_pathways} KEGG pathway maps across {kegg_cats} BRITE categories, plus {kegg_modules} numbered modules — pulled live from the KEGG REST API (not the backbone subset). Note KEGG\'s distinctive <i>disease</i> maps (Parkinson, Alzheimer, ALS…) that pull in mitochondrial genes — a vocabulary no other database here uses. Every row is <b>heat-tinted by mean expression</b>; expand to drill down.'}},
  {{id:'msigdb', name:'MSigDB Hallmark', cnt:'{msigdb_sets} sets', unit:'Gene set · flat, denoised',
    reading:'<b>Real Hallmark collection.</b> {msigdb_genes} of our mito genes land in {msigdb_sets} of the 50 MSigDB Hallmark sets (from the actual Hallmark GMT). No hierarchy — each set is a flat, curated signature. OXPHOS dominates, but the genes also scatter into Adipogenesis, Fatty-acid metabolism, Peroxisome… showing how Hallmark\'s coarse signatures cross-cut mito biology. Cards heat-tinted by mean expression.'}},
  {{id:'wikipathways', name:'WikiPathways', cnt:'2 pathways', unit:'Pathway · flat, diagram-titled',
    reading:'<b>Flat textbook diagrams.</b> No hierarchy — just community-curated pathway pages (WP111, WP78). Fresh and readable, but nothing to expand.'}},
];

function badge(id){{
  const m={{reactome:'{reactome_top}',mitocarta:'{mito_top}',go:'{go_terms}',kegg:'{kegg_pathways}',msigdb:'{msigdb_sets}',wikipathways:'2'}};
  return m[id];
}}

// ---- renderers ----
function collectGenes(node,acc){{
  (node.genes||[]).forEach(g=>acc.add(g));
  const kids=node.children||{{}};
  Object.keys(kids).forEach(k=>collectGenes(kids[k],acc));
  return acc;
}}
function meanExpr(genes){{
  const vs=[...genes].map(g=>DATA.expr[g]).filter(v=>v!=null);
  return vs.length? vs.reduce((a,b)=>a+b,0)/vs.length : null;
}}
function renderTreeNode(name,node){{
  const kids=node.children||{{}};
  const genes=node.genes||[];
  const kkeys=Object.keys(kids);
  const mv=meanExpr(collectGenes(node,new Set()));
  const t=exprTint(mv);
  const sStyle=`background:${{t.bg}};border-left:3px solid ${{t.bd}}`;
  if(!kkeys.length){{
    return `<details><summary style="${{sStyle}}"><span class="tw">·</span><span class="nm">${{name}}</span>`+
      `<span class="ct">${{genes.length}} genes</span></summary>`+
      `<div class="leafgenes">${{chips(genes)}}</div></details>`;
  }}
  let inner=kkeys.map(k=>renderTreeNode(k,kids[k])).join('');
  if(genes.length) inner+=`<div class="leafgenes">${{chips(genes)}}</div>`;
  return `<details><summary style="${{sStyle}}"><span class="tw">▸</span><span class="nm">${{name}}</span>`+
    `<span class="ct">${{kkeys.length}} sub</span></summary><div class="tree">${{inner}}</div></details>`;
}}
function renderMitocarta(){{
  const t=DATA.mitocarta;
  return Object.keys(t).sort().map(k=>renderTreeNode(k,t[k])).join('');
}}
function wmean(pairs){{   // [[value,weight],...] gene-count-weighted mean, ignoring null
  let sw=0,s=0;
  pairs.forEach(([v,w])=>{{ if(v!=null){{ s+=v*w; sw+=w; }} }});
  return sw? s/sw : null;
}}
function renderReactome(){{
  const r=DATA.reactome;
  return Object.keys(r).sort().map(grp=>{{
    const subs=r[grp];
    const nleaf=Object.values(subs).reduce((s,a)=>s+a.length,0);
    const subExpr={{}};
    Object.keys(subs).forEach(sub=>{{ subExpr[sub]=wmean(subs[sub].map(([pw,n,e])=>[e,n||1])); }});
    const grpExpr=wmean(Object.keys(subs).map(sub=>{{
      const tot=subs[sub].reduce((a,[pw,n])=>a+(n||1),0); return [subExpr[sub],tot];
    }}));
    let inner=Object.keys(subs).sort().map(sub=>{{
      const st=exprTint(subExpr[sub]);
      const rows=subs[sub].map(([pw,n,e,tot])=>{{
        const t=exprTint(e);
        const spec=(tot&&tot>0)?n/tot:null;          // mito fraction of the pathway
        const pct=spec===null?0:Math.round(spec*100);
        // core (mito-specific) = warm bar; shared (mito leaks into big pathway) = cool/grey
        const barC=spec===null?'#475569':(spec>=0.5?'#fb923c':spec>=0.15?'#fbbf24':'#64748b');
        const w=spec===null?0:Math.max(3,Math.round(spec*100));
        const bar=`<span title="${{n}} of ${{tot}} pathway genes are our mito genes" `+
          `style="display:inline-flex;align-items:center;gap:6px;flex:0 0 132px;justify-content:flex-end">`+
          `<span style="position:relative;width:64px;height:7px;border-radius:4px;background:#1e293b;overflow:hidden">`+
          `<span style="position:absolute;inset:0 ${{100-w}}% 0 0;background:${{barC}}"></span></span>`+
          `<span style="color:#94a3b8;font-variant-numeric:tabular-nums;min-width:54px;text-align:right">`+
          `${{n}}/${{tot||'?'}} ${{spec===null?'':'· '+pct+'%'}}</span></span>`;
        return `<div style="display:flex;justify-content:space-between;align-items:center;font-size:12px;padding:4px 8px;`+
          `color:#cbd5e1;border-radius:6px;background:${{t.bg}};border-left:3px solid ${{t.bd}};margin:2px 0">`+
          `<span style="flex:1 1 auto">${{pw}}</span>${{bar}}</div>`;
      }}).join('');
      return `<details><summary style="background:${{st.bg}};border-left:3px solid ${{st.bd}}">`+
        `<span class="tw">▸</span><span class="nm">${{sub}}</span>`+
        `<span class="ct">${{subs[sub].length}} pathways</span></summary><div class="tree">${{rows}}</div></details>`;
    }}).join('');
    const gt=exprTint(grpExpr);
    return `<details><summary style="background:${{gt.bg}};border-left:3px solid ${{gt.bd}}">`+
      `<span class="tw">▸</span><span class="nm">${{grp}}</span>`+
      `<span class="ct">${{nleaf}} pathways</span></summary><div class="tree">${{inner}}</div></details>`;
  }}).join('');
}}
function renderUnitGroups(obj){{
  return Object.keys(obj).map(grp=>{{
    const units=obj[grp];
    const cards=units.map(u=>
      `<div class="ucard"><div class="uname">${{u.unit}}</div>`+
      `<div class="umeta">${{(u.genes||[]).length}} backbone genes</div>${{chips(u.genes)}}</div>`).join('');
    return `<div class="col"><h3>${{grp}}</h3>${{cards}}</div>`;
  }}).join('');
}}
function renderGO(){{
  const cols=Object.keys(DATA.go).map(grp=>{{
    const units=DATA.go[grp];
    const cards=units.map(u=>{{
      const t=exprTint(meanExpr(new Set(u.genes)));
      return `<div class="ucard" style="border-left:3px solid ${{t.bd}};background:${{t.bg}}">`+
        `<div class="uname">${{u.unit}}</div>`+
        `<div class="umeta">${{u.genes.length}} of our mito genes</div>`+
        chips(u.genes)+`</div>`;
    }}).join('');
    return `<div class="col"><h3>${{grp}} <span class="ct">${{units.length}}</span></h3>${{cards}}</div>`;
  }}).join('');
  return `<div class="cols">${{cols}}</div>`;
}}
function renderKEGG(){{
  const t=DATA.kegg;
  return Object.keys(t).sort().map(k=>renderTreeNode(k,t[k])).join('');
}}
function renderWiki(){{ return renderUnitGroups(DATA.wikipathways); }}
function renderMsigdb(){{
  const sets=DATA.msigdb.sets;
  const cards=sets.map(s=>{{
    const mv=meanExpr(new Set(s.genes));
    const t=exprTint(mv);
    return `<div class="ucard" style="border-left:3px solid ${{t.bd}};background:${{t.bg}}">`+
      `<div class="uname">${{s.unit}}</div>`+
      `<div class="umeta">${{s.genes.length}} of our genes · ${{s.n_set}} in set</div>`+
      chips(s.genes)+`</div>`;
  }}).join('');
  return `<div class="cols">${{cards}}</div>`;
}}

const RENDER={{reactome:renderReactome,mitocarta:renderMitocarta,go:renderGO,
  kegg:renderKEGG,msigdb:renderMsigdb,wikipathways:renderWiki}};

function select(id){{
  document.querySelectorAll('.tab').forEach(t=>t.classList.toggle('active',t.dataset.id===id));
  const L=LENSES.find(l=>l.id===id);
  const panel=document.getElementById('panel');
  panel.innerHTML=
    `<div class="panel-head"><h2>${{L.name}}</h2>`+
    `<span class="unit">${{L.unit}}</span></div>`+
    `<div class="reading">${{L.reading}}</div>`+
    RENDER[id]();
}}

// ---- build tabs ----
const tabsEl=document.getElementById('tabs');
LENSES.forEach((L,i)=>{{
  const b=document.createElement('button');
  b.className='tab'+(i===0?' active':'');
  b.dataset.id=L.id;
  b.innerHTML=`${{L.name}} <span class="cnt">${{badge(L.id)}}</span>`;
  b.onclick=()=>select(L.id);
  tabsEl.appendChild(b);
}});
select('reactome');
</script>
</body>
</html>"""
