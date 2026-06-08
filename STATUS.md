# wholeCellViz — Project Status & Next Steps

> **As of:** 2025-06-08, commit b31ddf8
> **Branch:** generalize-viz (up to date with remote)

## Executive Summary

✅ **Core visualization is working** — 5-level interactive viz with expression data, genome overlay, compartment explorer, pathway drill-down, and metabolic map.

❌ **Still hardcoded** — Mito/TCA as special cases, blood-only dataset, Reactome-only pathways, all state global.

🎯 **Next phase:** Extract CONFIG object to generalize beyond blood + mitochondria.

---

## What's Complete ✅

### Functionality
- **L1** Cell type selection (CellxGene UMAP)
- **L1a** Dynamic genome overlay (per selected cell type)
- **L1b** Generalized compartment explorer (click any GO-CC compartment)
- **L2–L3** Pathway drill (treemap + bars view, toggleable)
- **L3.5** Detail rail (right-side pathway inspector)
- **L4** TCA cycle metabolic map (Escher)

### Data Pipeline
- ✅ 18 Python build scripts documented (BUILD.md)
- ✅ Full build process reproducible (`./build.sh`)
- ✅ All JS data files generated and tested
- ✅ Per-cell-type expression lazy-fetching working

### Code & Docs
- ✅ README.md updated (wholeCellViz vision)
- ✅ ARCHITECTURE.md (hardcoding issues + roadmap)
- ✅ BUILD.md (data pipeline + dependencies)

---

## What's Hardcoded ❌

| Issue | Location | Impact | Effort to Fix |
|---|---|---|---|
| **Mito/TCA special cases** | Lines 109–110, 425, 841, etc. | Can't add other organelles easily | Medium (1–2 days) |
| **Blood dataset + 25 cell types** | Lines 176, 894–901, etc. | Can't swap tissues or omics | Medium (1–2 days) |
| **Only Reactome + MitoCarta** | Lines 14–15, imports | Can't add KEGG, Panther, etc. | Medium (Phase 2) |
| **Only GO Cellular Components** | Line 177 | Can't swap compartment ontology | Small (config) |
| **Global variables** | Lines 631–632, 645–647, 797–798, etc. | Code hard to test/refactor | Large (Phase 2) |
| **Single 3083-line HTML file** | entire file | No separation of concerns | Large (Phase 2–3) |

---

## Build & Data Status

### All Data Files Generated ✅
- `mito_essential.js` (181 KB) — Mito pathways + essential genes
- `cyto_reactome_data_all_celltypes.js` (711 KB) — Reactome subgroups (all 25 cell types)
- `gene_expr_loci.js` (61 KB) — Gene positions
- `l3r_values_all.js` (~500 KB) — Per-cell-type pathway RNA values
- `escher_tca_inline.js` (19 KB) — TCA map
- `leaf_catalysts.js` (~5 KB) — Catalyst annotations
- `data/gene_expr/{celltype}.json` — Per-cell-type loci (25 files)

### Rebuild
Run `./build.sh` or individually: `python analysis/build_mito_essential.py` etc. (see BUILD.md)

---

## Refactoring Roadmap

### Phase 1: Extract CONFIG (1–2 days)
**Goal:** Move hardcoded values into a config object.

**Scope:**
- Extract 25 cell types + hue map
- Extract compartment metadata (Mito, ER, Golgi, etc.)
- Extract pathway sources (Reactome, MitoCarta, eventually KEGG)
- Extract data paths

**Benefit:** Can swap datasets/compartments without touching HTML.

**Start here** for immediate ROI.

### Phase 2: Modularize (2–3 days)
**Goal:** Extract classes from monolithic HTML.

**Modules:**
- `CompartmentExplorer` — Treemap + bars for any compartment
- `PathwayViewer` — Pathway drill-down (generic)
- `GenomeViz` — Karyotype + chromosome views
- `DataStore` — Central cache
- `VisualizationState` — App-wide state machine

**Benefit:** Code becomes testable; easier to add features.

### Phase 3: Data Pipeline & Versioning (1–2 days)
**Goal:** Versioned, reproducible builds.

**Changes:**
- Build scripts read from config (not hardcoded)
- Outputs: `v2_tabula_sapiens_blood_mitocarta3.0.json` (versioned)
- Manifest: `{ cellTypes, compartments, pathways, timestamp }`
- No inline globals; fetch on demand

**Benefit:** Run same analysis with different versions; easy rollback.

### Phase 4: Generalization (2–4 weeks)
**Goal:** Support other organelles, tissues, omics.

**Includes:**
- Add 1–2 other organelles (peroxisome, ER)
- Support KEGG pathway DB
- Add proteomics + metabolomics layers
- Custom dataset upload with metadata

---

## What's NOT Done

- [ ] Other pathway maps (OXPHOS, glycolysis, etc.)
- [ ] Peroxisome, ER, Golgi, lysosome pathways
- [ ] Proteomics + metabolomics layers
- [ ] Tabula Sapiens other tissues (heart, lung, etc.)
- [ ] Network views (Cytoscape) for pathways
- [ ] KEGG pathway support
- [ ] Custom database support

---

## Files to Know

### Core Visualization
- `results/transcriptome_multilevel_viz.html` — Main app (3083 lines)
- `results/*.js` — Data files (mito_essential, cyto_reactome, etc.)

### Documentation
- **[ARCHITECTURE.md](ARCHITECTURE.md)** — Hardcoding analysis + roadmap
- **[BUILD.md](BUILD.md)** — Data pipeline documentation
- **README.md** — Project vision
- `DOCUMENTATION_INDEX.md` — All docs index
- `IMPLEMENTATION_PLAN.md` — Earlier restructuring (may be stale)

### Build System
- `analysis/build_*.py` — 18 Python scripts
- `BUILD.md` — Full pipeline + build order
- `build.sh` — Quick full build (create with BUILD.md instructions)

### Data
- `data/ts_blood_celltype_means.tsv` — Expression (main input)
- `data/Ensembl2Reactome_All_Levels.txt` — Pathway membership
- `data/mitocarta3.tsv` — Mito genes
- `data/go_slim_generic.tsv` — GO Slim terms
- `data/essential_genes.json` — Annotated essential genes
- `results/data/gene_expr/{celltype}.json` — Per-cell-type loci

---

## How to Resume

1. **Understand current state** → Read this file + ARCHITECTURE.md
2. **Test the viz** → Open `results/transcriptome_multilevel_viz.html` in browser
3. **If rebuilding data** → See BUILD.md for full pipeline
4. **Next work** → Choose from Phase 1–4 roadmap

**Recommended first task:** Phase 1 (Extract CONFIG) — unblocks everything downstream.

---

## Questions?

See ARCHITECTURE.md for deep analysis. See BUILD.md for data pipeline details.

For next session, consider prioritizing:
- Phase 1 (CONFIG extraction) — fastest ROI
- Add a second organelle to test generalization
- Which omics data is ready to integrate?
