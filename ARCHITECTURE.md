# wholeCellViz Architecture & Roadmap

## Current State

A single-page visualization (`results/transcriptome_multilevel_viz.html`, 3083 lines) exploring human blood transcriptomics across 5 scales:

1. **Level 1** — Cell type populations (CellxGene UMAP embed)
2. **Level 1a** — Genomic context (karyotype → chromosome → genes)
3. **Level 1b** — Cellular compartments (GO Cellular Components)
4. **Level 2–3½** — Pathways within a selected compartment (Reactome, MitoCarta)
5. **Level 4** — Detailed pathway maps (TCA cycle via Escher.js)

Data: **Tabula Sapiens blood** (85,233 cells × 25 cell types) + pre-computed expression per cell type.

---

## Critical Hardcoding Issues

### 1. Mitochondrion & TCA Cycle Hardcoded as Special Cases

- `mito_essential.js` (181 KB) globally injected; contains 1000+ pathway definitions
- TCA cycle is hardcoded as Level 2 drill-down from "Mitochondrion" only
- `drillTo()` function has hardcoded Level 2 = Mito, Level 4 = TCA
- Navigation UI items for Mito/TCA are hidden from the nav menu but still in DOM
- `dlMitoView()` function only works for mitochondrial pathways
- Legend, labels, and filters all reference Mitochondrion by name

**Impact:** Adding a second organelle (peroxisome, ER, lysosome) requires duplicating all this code.

### 2. Blood Dataset & Cell Type Selection Hardcoded

- Only Tabula Sapiens blood supported; sidebar says "Tabula Sapiens blood · 85,233 cells"
- `selectCT()` has 25 hardcoded cell type names + color hues (lines 894–901)
- Expression upload UI assumes users will upload "Neutrophil" and "Monocyte" columns
- Only neutrophil & classical monocyte get pathway drill-down; others only get expression overlay
- UMAP data (`UMAP_DATA.ct`, `UMAP_DATA.ct_summary`) assumed to be 25 cell types

**Impact:** Cannot easily swap in Tabula Sapiens + different tissue, or a different single-cell dataset.

### 3. No Abstraction for Pathways or Ontologies

- **Pathways:** Only Reactome (via `cyto_reactome_data_all_celltypes.js`) and MitoCarta (via `mito_essential.js`)
  - No way to add KEGG, Panther, custom databases
  - Data loaded as inline JS globals; no schema or versioning
- **Compartment ontology:** Only GO Cellular Components hardcoded
  - No swappable source; assumes specific CC term names ("Mitochondrion", "Ribosome", etc.)
- **Gene identifiers:** Assumes Ensembl gene symbols; no support for Entrez ID, Uniprot, etc.

### 4. Global State, No Encapsulation

- All state lives on `window`: `window.VIZ_MODE`, `window._uploadedExpr`, `window.CT_LOCI`, `UMAP_DATA`, etc.
- Functions are procedural; no classes or modules
- 3083-line HTML file couples markup, styles, and logic
- No clear separation between viz layers (genome, compartments, pathways)

### 5. Data Loading Assumptions

- Lazy-fetch per cell type: `fetch('data/gene_expr/' + cellTypeName + '.json')`
  - Hardcoded directory structure; no config
- All Reactome/MitoCarta data loaded upfront (no streaming or on-demand fetch)
- Build scripts generate globals (`UMAP_DATA`, `L3R_VALUES`, etc.) — no manifest or versioning

---

## Visualization Layers & Abstraction Needs

### Level 1 — Cell Type Populations
**Current:** CellxGene iframe (forked build with postMessage bridge)  
**Hardcoded:** 25 blood cell types; UMAP coordinates  
**To generalize:**
- Config: `{ dataSource, cellTypes, umap_url, embedding_type }`
- Support tissue metadata (lung, heart, etc.)

### Level 1a — Genomic Context
**Current:** Karyotype → chromosome zoom → gene markers  
**Hardcoded:** Human reference genome (CHR_FUNC, chromosome lengths)  
**To generalize:**
- Reference genome config; gene position database
- Support non-human genomes? (probably defer)

### Level 1b — Cellular Compartments
**Current:** GO Cellular Components treemap (hard-coded to show Mitochondrion as orange, special-cased)  
**Hardcoded:** GO CC term selection; Mitochondrion gets drill-down, others don't  
**To generalize:**
- Config: `{ compartmentOntology, compartmentSource, defaultCompartment, drilldownCompartments }`
- Generic `dlCompartmentView()` for any compartment, not just Mito
- Support custom compartment hierarchies (GO CC → GO full → custom organelle classifications)

### Level 2–3½ — Pathways
**Current:** Reactome subgroups (bar view) + MitoCarta treemap + filtering UI  
**Hardcoded:** Mitochondrial-specific filters (">10% mito genes"), labels, colors  
**To generalize:**
- `PathwayExplorer` class: `{ compartment, pathwayDB, expressionData, cellType }`
- Render bars, treemap, or network view based on pathway DB structure
- Plug-in custom pathway databases

### Level 4 — Detailed Pathway Maps
**Current:** TCA cycle via Escher.js (SVG metabolic map)  
**Hardcoded:** TCA as the only detail view; map file embedded  
**To generalize:**
- Config: `{ compartment, detailViewType: 'escher_map' | 'network' | 'table', mapId }`
- Support Escher maps for other pathways (glycolysis, OXPHOS, etc.)
- Support non-metabolic detail views (protein complexes, regulatory networks)

---

## Recommended Refactoring

### Phase 1: Extract Hardcoded Values (1–2 days)

Create `config.js`:
```javascript
const CONFIG = {
  dataSource: {
    name: 'Tabula Sapiens',
    tissue: 'blood',
    cellCount: 85233,
    cellTypes: ['classical monocyte', 'neutrophil', ...],
  },
  expression: {
    format: 'tsv',
    geneIdType: 'symbol',
    sampleNames: { neutrophil: 0, monocyte: 1 },
  },
  ontologies: {
    compartments: { source: 'GO', namespace: 'cellular_component' },
  },
  pathways: {
    reactome: { source: 'Reactome', version: '88' },
    mitocarta: { source: 'MitoCarta', version: '3.0' },
  },
  compartments: {
    mitochondrion: {
      goId: 'GO:0005739',
      hasPathways: true,
      pathwayDB: 'mitocarta',
      hasDetailView: true,
      detailViewType: 'tca_escher',
    },
    // ... other compartments
  },
};
```

**Benefit:** All hardcoded strings in one place; easier to swap datasets or add compartments.

### Phase 2: Modularize Visualization (2–3 days)

Split HTML into modules:
- `js/CompartmentExplorer.js` — generic treemap + bars for any compartment
- `js/PathwayViewer.js` — pathway detail view (bars, network, map)
- `js/DataStore.js` — central cache for expression, pathways, ontologies
- `js/State.js` — app-wide state machine
- `js/GenomeViz.js` — karyotype + chromosome views

**Benefit:** Mito + TCA become plug-in compartments; adding peroxisome doesn't require code changes.

### Phase 3: Data Pipeline & Versioning (1–2 days)

- Build scripts save to `v2_tabula_sapiens_monocyte_mitocarta.json` (versioned, immutable)
- Manifest: `{ compartments: { mitochondrion: { pathways: [...], version: 'MitoCarta 3.0' } }, cellTypes: [...], timestamp: '2025-06-08' }`
- Fetch on demand; cache locally
- No inline globals

**Benefit:** Reproducible; easy to run analyses with different pathway versions or cell types.

### Phase 4: Generalization (2–4 weeks)

- Add 1–2 other organelles (peroxisome, ER)
- Support KEGG pathway database
- Add non-transcriptomic layer (e.g., protein abundance from proteomics)
- Custom dataset upload with user-provided metadata (cell types, ontologies)

---

## Data Files & Dependencies

### Current Files (Redundancy Check)

| File | Size | Purpose | Status |
|------|------|---------|--------|
| `mito_essential.js` | 181 KB | MitoCarta 3.0 pathways | **Keep** |
| `cyto_reactome_data.js` | 392 KB | Reactome (ClassicalMonocyte + Neutrophil) | **Check for redundancy** |
| `cyto_reactome_data_all_celltypes.js` | 711 KB | Reactome (all 25 cell types) | **Is _data.js unused?** |
| `gene_expr_loci.js` | ~61 KB | Gene positions + genomic context | **Keep** |
| `l3r_values_all.js` | ? | Per-cell-type Reactome subgroup RNA values | **Keep** |
| `leaf_catalysts.js` | ? | Reactome catalyst assignments | **Check usage** |
| `escher_tca_inline.js` | ~19 KB | TCA cycle map (Escher) | **Keep, but rename & document** |

**Action items:**
1. Verify `cyto_reactome_data.js` is not used (if `cyto_reactome_data_all_celltypes.js` exists, can delete old one?)
2. Document build process: which Python scripts generate which files, in what order
3. Add data manifest with timestamps & versions

---

## Next Steps

1. **Rename directory** from `transcriptome-go-visualization` to `wholeCellViz` (local rename OK; update remote later)
2. **Update README** ✅ Done
3. **Create ARCHITECTURE.md** ✅ Done
4. **Extract CONFIG** — reduce hardcoded cell types, compartments, and dataset names
5. **Document build pipeline** — record which scripts generate which data files and dependencies

---

## Future: Multi-Omics Support

Once transcriptomics generalization is solid:

- **Proteomics:** Similar workflow but use protein abundance instead of RNA
- **Metabolomics:** Map metabolites to pathways; different visualization (metabolite concentrations)
- **Chromatin/Epigenomics:** Gene activity (ATAC, scNMT)
- **Integration:** Show expression + protein + metabolite + chromatin for same gene

Single unified UI across all omics, with toggles to switch data types per level.
