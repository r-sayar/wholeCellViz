"""
Add the mito-specificity bar to Level 3½ of the MAIN visualization.

    specificity(pathway) = (our mito genes in pathway) / (total Reactome genes in pathway)

A long warm bar = a CORE mito pathway (mostly mito genes); a faint bar = a SHARED
pathway where a few multifunctional mito genes leak into a large non-mito set.

Adapted from docs/HANDOFF_specificity_into_main.md. The main file has drifted from
the _specbar prototype: Level 3½ now renders one BAR per subgroup (drawReactome,
each bar carries d.id/d.ng) plus a root-group-rollup treemap (drawReactomeTreemap,
tiles have NO per-pathway id). So the per-tile bar from the prototype is ported onto
the per-subgroup BARS view, and onto each click-panel leaf row. Numerator (d.ng/l.ng)
already lives in the file; only the denominator (L3R_TOTAL) is computed here.

Not idempotent: each replacement asserts exactly one match, so a second run fails.
"""
import json, re
from collections import defaultdict

F = 'results/transcriptome_multilevel_viz.html'   # TARGET = main file
html = open(F).read()

# --- compute L3R_TOTAL: pid -> total Homo sapiens Reactome genes ------------
pids = set(re.findall(r'R-HSA-\d+', html))
total = defaultdict(set)
with open('data/reactome_gene2pathway.txt') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) < 6 or p[5] != 'Homo sapiens':
            continue
        if p[1] in pids:
            total[p[1]].add(p[0])
tot = {pid: len(g) for pid, g in total.items()}
missing = [p for p in pids if p not in tot]
assert not missing, f"{len(missing)} pids have no gene2pathway rows: {missing[:5]}"
totjson = json.dumps(tot, separators=(',', ':'))
print(f"L3R_TOTAL: {len(tot)} pathways")


def sub(old, new, label):
    global html
    assert html.count(old) == 1, f"[{label}] expected 1 match, got {html.count(old)}"
    html = html.replace(old, new)
    print("ok:", label)


# 1) inject L3R_TOTAL + add specificity line to the tooltip note ------------
old_note = "  SUBGROUPS.forEach(d=>{ d.note = 'Reactome: '+d.name+'\\n'+d.g+'\\nNeut='+d.neut+' · Mono='+d.mono+' · n='+d.ng+' genes'; });"
new_note = ("  const L3R_TOTAL = " + totjson + ";\n"
"  SUBGROUPS.forEach(d=>{\n"
"    const _t=L3R_TOTAL[d.id], _s=(_t&&_t>0)?Math.round(100*d.ng/_t):null;\n"
"    d.note = 'Reactome: '+d.name+'\\n'+d.g+'\\nNeut='+d.neut+' · Mono='+d.mono+' · n='+d.ng+' genes'\n"
"      + (_s===null?'':'\\nmito-specificity: '+d.ng+'/'+_t+' = '+_s+'% '+(_s>=50?'(core)':_s>=15?'(partial)':'(shared)'));\n"
"  });")
sub(old_note, new_note, "L3R_TOTAL + tooltip")

# 2) mito-specificity bar along each per-subgroup BAR's bottom edge ----------
#    (ported from the prototype's per-tile bar; anchored on the bars caption)
old_cap = """    svg.append('text').attr('x',W/2).attr('y',Hh-6)
      .attr('text-anchor','middle').attr('font-size',8).attr('fill','#64748b').attr('font-style','italic')
      .text('bar length ∝ total RNA counts · Reactome × MitoCarta 3.0 · Tabula Sapiens');"""
new_cap = """    // mito-specificity bar along the bottom edge of each subgroup bar: warm = core
    // mito pathway, grey = shared (a few mito genes leaking into a large non-mito set)
    rows.each(function(d){
      const tot=L3R_TOTAL[d.id], spec=(tot&&tot>0)?d.ng/tot:null;
      if(spec===null) return;
      const bw=Math.max(1,x(d[field])), by=rowH-4, h=2.5;
      const c=spec>=0.5?'#fb923c':spec>=0.15?'#fde047':'rgba(148,163,184,.7)';
      const g=d3.select(this);
      g.append('rect').attr('x',LW).attr('y',by).attr('width',bw).attr('height',h)
        .attr('rx',1).attr('fill','rgba(0,0,0,.18)').attr('pointer-events','none');
      g.append('rect').attr('x',LW).attr('y',by).attr('width',Math.max(1.5,bw*spec)).attr('height',h)
        .attr('rx',1).attr('fill',c).attr('pointer-events','none')
        .append('title').text(d.ng+'/'+tot+' = '+Math.round(spec*100)+'% mito-specific');
    });

    svg.append('text').attr('x',W/2).attr('y',Hh-6)
      .attr('text-anchor','middle').attr('font-size',8).attr('fill','#64748b').attr('font-style','italic')
      .text('bar length ∝ total RNA counts · thin bar = mito-specificity · Reactome × MitoCarta 3.0 · Tabula Sapiens');"""
sub(old_cap, new_cap, "per-subgroup spec bars")

# 3) specificity bars on each row of the click-panel pathway list -----------
old_leaf = """    const leafRows = leaves.map(l =>
      `<a href="${PB}${l.id}" target="_blank" rel="noopener" title="Open ${l.name} in Reactome PathwayBrowser"
         style="display:block;padding:3px 6px;border-radius:4px;color:#334155;text-decoration:none;font-size:12px;border-bottom:1px solid #f1f5f9"
         onmouseover="this.style.background='#eef2f7'" onmouseout="this.style.background='transparent'">
         ${l.id===d.id?'★ ':''}${l.name} <span style="color:#94a3b8;font-size:10px">· ${l.ng} genes</span></a>`).join('');"""
new_leaf = """    const specBar = (ng,tot)=>{
      const spec=(tot&&tot>0)?ng/tot:null;
      const w=spec===null?0:Math.max(3,Math.round(spec*100));
      const c=spec===null?'#cbd5e1':(spec>=0.5?'#ea580c':spec>=0.15?'#f59e0b':'#94a3b8');
      const tip=spec===null?'?':(spec>=0.5?'core mito pathway':spec>=0.15?'partly mito':'shared — mito leaks into a large pathway');
      return `<span title="${ng} of ${tot} pathway genes are our mito genes — ${tip}" `+
        `style="display:inline-flex;align-items:center;gap:6px;flex:0 0 116px;justify-content:flex-end">`+
        `<span style="position:relative;width:54px;height:6px;border-radius:3px;background:#e2e8f0;overflow:hidden">`+
        `<span style="position:absolute;inset:0 ${100-w}% 0 0;background:${c}"></span></span>`+
        `<span style="color:#94a3b8;font-size:10px;font-variant-numeric:tabular-nums;min-width:44px;text-align:right">${ng}/${tot||'?'}</span></span>`;
    };
    const leafRows = leaves.map(l =>
      `<a href="${PB}${l.id}" target="_blank" rel="noopener" title="Open ${l.name} in Reactome PathwayBrowser"
         style="display:flex;align-items:center;gap:8px;padding:3px 6px;border-radius:4px;color:#334155;text-decoration:none;font-size:12px;border-bottom:1px solid #f1f5f9"
         onmouseover="this.style.background='#eef2f7'" onmouseout="this.style.background='transparent'">
         <span style="flex:1 1 auto">${l.id===d.id?'★ ':''}${l.name}</span>${specBar(l.ng, L3R_TOTAL[l.id])}</a>`).join('');"""
sub(old_leaf, new_leaf, "leaf list spec bars")

# 4) explanatory hint in the panel's "Pathways" header ----------------------
old_hdr = '<div style="font-size:10px;font-weight:700;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin-bottom:4px">Pathways (click → Reactome)</div>'
new_hdr = '<div style="font-size:10px;font-weight:700;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin-bottom:4px">Pathways (click → Reactome) <span style="font-weight:400;text-transform:none;letter-spacing:0">· bar = mito-specificity (mito ÷ total genes)</span></div>'
sub(old_hdr, new_hdr, "panel header hint")

# 5) extend the Level 3½ section description --------------------------------
old_sd = "Same two cell types as Level 3."
new_sd = "Same two cell types as Level 3. <strong>Each bar carries a thin mito-specificity bar</strong> along its bottom edge (and per-pathway in the click panel): a warm bar = a <strong>core</strong> mito pathway (mostly mito genes); a faint bar = a <strong>shared</strong> pathway where a few multifunctional mito genes leak into a large non-mito set (e.g. Muscle contraction, Death Receptor Signaling)."
sub(old_sd, new_sd, "section description")

open(F, 'w').write(html)
print("wrote", F, len(html), "bytes")
