"""
Patch transcriptome_multilevel_viz.html to replace the schematic Level-5 UMAP
with a real scatter plot from ts_blood.h5ad (X_umap coords, mito fraction colouring).
"""
import json, re, sys

HTML_IN  = "results/transcriptome_multilevel_viz.html"
HTML_OUT = "results/transcriptome_multilevel_viz.html"
JSON_IN  = "data/umap_cells_compact.json"

data = json.load(open(JSON_IN))
n_shown   = len(data["cells"])
n_total   = data["n_total"]
n_ct      = len(data["ct"])
mf_range  = data["mf_range"]
JSON_STR  = json.dumps(data, separators=(",", ":"))

html = open(HTML_IN).read()

# ── 1. Update description paragraph ─────────────────────────────────────────
OLD_DESC = (
    '  <p class="sd">Schematic UMAP coloured by <strong>mitochondrial gene expression</strong> (amber = high OXPHOS activity; blue = low).\n'
    '  Bubble size ∝ <strong>total RNA counts</strong> across all genes (Tabula Sapiens blood).\n'
    '  Bubble size = total mitochondria-annotated genes detected. Hover for breakdown.</p>'
)
NEW_DESC = (
    '  <p class="sd">Real UMAP (scVI embeddings) from Tabula Sapiens blood.'
    ' Dual-channel encoding (Munzner): <strong>hue</strong> = cell type identity'
    ' (25 types, golden-angle spacing); <strong>saturation</strong> = mitochondrial fraction'
    ' (share of counts from MitoCarta 3.0 genes) — grey = low activity, vivid = high.'
    f' {n_shown:,} / {n_total:,} cells shown. Hover for cell type &amp; exact mito fraction.</p>'
)
assert OLD_DESC in html, "Description paragraph not found — check whitespace"
html = html.replace(OLD_DESC, NEW_DESC)

# ── 2. Remove warning div ─────────────────────────────────────────────────────
OLD_WARN = '    <div class="warn">⚠️ Schematic UMAP — positions and scores estimated from published cell-type biology.</div>\n'
assert OLD_WARN in html, "Warning div not found"
html = html.replace(OLD_WARN, "")

# ── 3. Replace initCT function ────────────────────────────────────────────────
# Find its exact boundaries
START_MARKER = "// LEVEL 5 — Cell types (D3) — mitochondrial activity\n// ════════════════════════════════════════════════════\n(function initCT(){"
END_MARKER   = "\n\n// ════════════════════════════════════════════════════\n// LEVEL 5 (alt view) — Andrews curves"

start_pos = html.index(START_MARKER)
end_pos   = html.index(END_MARKER)
old_block = html[start_pos:end_pos]

short_names = {
    "CD4-positive, alpha-beta T cell":                                    "CD4⁺ T",
    "CD4-positive, alpha-beta memory T cell":                             "CD4⁺ memory T",
    "CD8-positive, alpha-beta T cell":                                    "CD8⁺ T",
    "CD8-positive, alpha-beta cytokine secreting effector T cell":        "CD8⁺ eff. T",
    "naive thymus-derived CD4-positive, alpha-beta T cell":               "Naive CD4⁺ T",
    "classical monocyte":                                                  "Mono (cl.)",
    "non-classical monocyte":                                              "Mono (non-cl.)",
    "monocyte":                                                            "Monocyte",
    "CD141-positive myeloid dendritic cell":                              "mDC",
    "plasmacytoid dendritic cell":                                         "pDC",
    "erythrocyte":                                                         "Erythrocyte",
    "neutrophil":                                                          "Neutrophil",
    "granulocyte":                                                         "Granulocyte",
    "hematopoietic stem cell":                                             "HSC",
    "common myeloid progenitor":                                           "CMP",
    "mature NK T cell":                                                    "NKT",
    "type I NK T cell":                                                    "NKT (type I)",
    "T cell":                                                              "T cell",
    "basophil":                                                            "Basophil",
    "plasma cell":                                                         "Plasma cell",
    "plasmablast":                                                         "Plasmablast",
    "macrophage":                                                          "Macrophage",
    "memory B cell":                                                       "Memory B",
    "naive B cell":                                                        "Naive B",
    "platelet":                                                            "Platelet",
}
short_names_js = json.dumps(short_names, indent=2)

# Build ct_name → hue mapping using golden-angle spacing for max discrimination
# (Munzner: hue = best channel for categorical; saturation = ordered quantitative)
ct_sorted = data["ct"]   # alphabetical from extract script
golden_angle = 137.508   # degrees
hue_map_js = json.dumps({name: round((i * golden_angle) % 360, 1)
                         for i, name in enumerate(ct_sorted)})

new_block = f"""// LEVEL 5 — Cell types (D3) — real UMAP, Tabula Sapiens blood
// ════════════════════════════════════════════════════
// scVI UMAP coords from ts_blood.h5ad · MitoCarta 3.0 mito fraction
// Colour encoding (Munzner channel-independence):
//   Hue         = cell type identity (golden-angle spacing, 25 cats)
//   Saturation  = mito fraction (low → grey; high → vivid)
const UMAP_DATA = {JSON_STR};

(function initCT(){{
  const {{ct: ctNames, cells, ct_summary: ctSum, mf_range: mfRange}} = UMAP_DATA;

  // Hue per cell type — golden-angle spacing maximises pairwise discrimination
  const HUE = {hue_map_js};
  const hues = ctNames.map(n => HUE[n]);

  // Colour: hue = identity, saturation = mito fraction (Munzner dual-channel)
  //   mf=0 → sat 14% (near-grey)   mf=1 → sat 90% (vivid)
  const cellColor = d => {{
    const h = hues[d[2]];
    const s = (14 + d[3] * 76).toFixed(1);
    return `hsl(${{h}},${{s}}%,50%)`;
  }};
  // Full-saturation label colour (darker L for contrast on white bg)
  const labelColor = i => `hsl(${{hues[i]}},70%,34%)`;

  const container = document.getElementById('ct-plot');
  const W = Math.max(600, container.parentElement.clientWidth - 28);
  const H = 500;
  const m = {{t: 24, r: 175, b: 50, l: 55}};
  const iW = W - m.l - m.r, iH = H - m.t - m.b;

  const xPad = 1.5, yPad = 1.5;
  const xs = cells.map(c => c[0]), ys = cells.map(c => c[1]);
  const xS = d3.scaleLinear()
    .domain([d3.min(xs) - xPad, d3.max(xs) + xPad]).range([0, iW]);
  const yS = d3.scaleLinear()
    .domain([d3.min(ys) - yPad, d3.max(ys) + yPad]).range([iH, 0]);

  const svg = d3.select('#ct-plot').append('svg').attr('width', W).attr('height', H);
  const g = svg.append('g').attr('transform', `translate(${{m.l}},${{m.t}})`);

  // Grid lines
  g.append('g').attr('transform', `translate(0,${{iH}})`)
    .call(d3.axisBottom(xS).ticks(6).tickSize(-iH).tickFormat(''))
    .call(a => a.select('.domain').remove())
    .call(a => a.selectAll('line').attr('stroke', '#f0f4ff').attr('stroke-dasharray', '2,2'));
  g.append('g')
    .call(d3.axisLeft(yS).ticks(6).tickSize(-iW).tickFormat(''))
    .call(a => a.select('.domain').remove())
    .call(a => a.selectAll('line').attr('stroke', '#f0f4ff').attr('stroke-dasharray', '2,2'));

  // Axis ticks
  g.append('g').attr('transform', `translate(0,${{iH}})`)
    .call(d3.axisBottom(xS).ticks(6))
    .call(a => a.selectAll('text').attr('font-size', 9).attr('fill', '#64748b'))
    .call(a => a.select('.domain').attr('stroke', '#e2e8f0'));
  g.append('g')
    .call(d3.axisLeft(yS).ticks(6))
    .call(a => a.selectAll('text').attr('font-size', 9).attr('fill', '#64748b'))
    .call(a => a.select('.domain').attr('stroke', '#e2e8f0'));

  // Axis labels
  svg.append('text').attr('x', m.l + iW / 2).attr('y', H - 6)
    .attr('text-anchor', 'middle').attr('font-size', 11).attr('fill', '#475569')
    .text('UMAP 1');
  svg.append('text').attr('transform', `translate(14,${{m.t + iH / 2}}) rotate(-90)`)
    .attr('text-anchor', 'middle').attr('font-size', 11).attr('fill', '#475569')
    .text('UMAP 2');

  // Cell dots (shuffled so no type dominates by draw order)
  const shuffled = [...cells].sort(() => Math.random() - 0.5);
  g.selectAll('circle.cell').data(shuffled).join('circle').attr('class', 'cell')
    .attr('cx', d => xS(d[0])).attr('cy', d => yS(d[1]))
    .attr('r', 2.2).attr('fill', d => cellColor(d))
    .attr('opacity', 0.75).style('cursor', 'pointer')
    .on('mouseover', (e, d) => {{
      const rawMf = ((mfRange[0] + d[3] * (mfRange[1] - mfRange[0])) * 100).toFixed(1);
      showTip(e, ctNames[d[2]] + '\\nMito fraction: ' + rawMf + '%');
    }})
    .on('mousemove', moveTip).on('mouseout', hideTip);

  // Cell-type centroid labels (coloured by hue, white stroke for legibility)
  const shortNames = {short_names_js};
  Object.entries(ctSum).forEach(([name, [cx, cy, mfMean, n]]) => {{
    if (n < 50) return;
    const ctIdx = ctNames.indexOf(name);
    const label = shortNames[name] || name;
    g.append('text')
      .attr('x', xS(cx)).attr('y', yS(cy))
      .attr('text-anchor', 'middle').attr('dominant-baseline', 'middle')
      .attr('font-size', 9).attr('font-weight', '600')
      .attr('fill', labelColor(ctIdx))
      .attr('stroke', 'white').attr('stroke-width', 2.5).attr('paint-order', 'stroke')
      .attr('pointer-events', 'none').text(label);
  }});

  // ── Saturation legend (right side) ──────────────────────────────────────
  // Shows grey→vivid gradient for a reference hue (220°),
  // labelled with actual mito-fraction percentages.
  const defs = svg.append('defs');
  const REF_HUE = 220; // reference hue for saturation swatch
  const grad = defs.append('linearGradient').attr('id', 'ctcbGrad')
    .attr('x1','0').attr('x2','0').attr('y1','1').attr('y2','0');
  [0, 0.25, 0.5, 0.75, 1].forEach(t => {{
    const s = (14 + t * 76).toFixed(1);
    grad.append('stop').attr('offset', (t * 100) + '%')
      .attr('stop-color', `hsl(${{REF_HUE}},${{s}}%,50%)`);
  }});

  const cbX = m.l + iW + 20, cbY = m.t + iH * 0.15, cbH = iH * 0.5, cbW = 13;
  svg.append('rect').attr('x', cbX).attr('y', cbY).attr('width', cbW).attr('height', cbH)
    .attr('fill', 'url(#ctcbGrad)').attr('rx', 2)
    .attr('stroke', '#e2e8f0').attr('stroke-width', 0.5);

  const pctLo = +(mfRange[0] * 100).toFixed(1), pctHi = +(mfRange[1] * 100).toFixed(1);
  const cbScale = d3.scaleLinear().domain([pctLo, pctHi]).range([cbY + cbH, cbY]);
  svg.append('g').attr('transform', `translate(${{cbX + cbW}},0)`)
    .call(d3.axisRight(cbScale).ticks(4).tickSize(3).tickFormat(d => d.toFixed(0) + '%'))
    .call(a => a.select('.domain').remove())
    .call(a => a.selectAll('text').attr('font-size', 9).attr('fill', '#64748b'));

  // Legend title (2 lines)
  svg.append('text').attr('x', cbX + cbW / 2).attr('y', cbY - 16)
    .attr('text-anchor','middle').attr('font-size', 9).attr('fill','#475569').text('Mito');
  svg.append('text').attr('x', cbX + cbW / 2).attr('y', cbY - 6)
    .attr('text-anchor','middle').attr('font-size', 9).attr('fill','#475569').text('fraction');

  // Low/high labels below/above bar
  svg.append('text').attr('x', cbX + cbW / 2).attr('y', cbY + cbH + 12)
    .attr('text-anchor','middle').attr('font-size', 8).attr('fill','#94a3b8').text('grey = low');
  svg.append('text').attr('x', cbX + cbW / 2).attr('y', cbY - 26)
    .attr('text-anchor','middle').attr('font-size', 8).attr('fill','#94a3b8').text('vivid = high');

  // Channel key (small note)
  const keyY = cbY + cbH + 32;
  svg.append('text').attr('x', cbX).attr('y', keyY)
    .attr('font-size', 8).attr('fill','#64748b').text('Hue = cell type');
  svg.append('text').attr('x', cbX).attr('y', keyY + 11)
    .attr('font-size', 8).attr('fill','#64748b').text('Sat. = mito frac.');

  // Footnote
  svg.append('text').attr('x', m.l).attr('y', H - 34)
    .attr('font-size', 8).attr('fill', '#94a3b8')
    .text(`Real UMAP (scVI) · Tabula Sapiens blood · {n_shown:,} / {n_total:,} cells · {n_ct} cell types`);
}})();

"""

html = html[:start_pos] + new_block + html[end_pos:]

with open(HTML_OUT, "w") as fh:
    fh.write(html)

print(f"Written {HTML_OUT}")
print(f"Size: {len(html):,} bytes")
