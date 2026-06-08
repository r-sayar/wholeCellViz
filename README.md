# wholeCellViz

Interactive visualization of cells, cell types and tissues holistically. Focused right now on transcriptomic data, but designed to expand into all omics (proteomics, metabolomics, etc.).

Open any of the HTML files in `results/` directly in a browser — no server needed.

## Main Visualization

| File | Description |
|------|-------------|
| [`results/transcriptome_multilevel_viz.html`](results/transcriptome_multilevel_viz.html) | **Main viz** — Explore gene expression from cell type populations (Level 1) → genomic context (Level 1a) → cellular compartments (Level 1b) → pathways (Levels 2–3½) → detailed pathway maps (Level 4). Supports custom expression data upload. |
| [`results/index.html`](results/index.html) | Landing page with links to all visualizations. |

### Prototype & Exploratory Visualizations

| File | Description |
|------|-------------|
| [`results/database_lenses.html`](results/database_lenses.html) | Same multilevel expression data explored through 8 different biological vocabularies (GO, Reactome, KEGG, etc.). |
| [`results/database_crosswalk.html`](results/database_crosswalk.html) | Interactive mapping between gene identifiers and biological databases. |

## Architecture

**Current state:** Prototype integrating multi-omics data including transcriptomic data from Tabula Sapiens (85k cells, 25 cell types) and proteomics from PeptideAtlas human blood proteome.

**Design targets:**
- Expand omics integration across multiple tissues and cell types
- Generalize beyond mitochondria to other organelles (peroxisome, ER, Golgi, lysosome)
- Add additional omics layers (metabolomics, lipidics, post-translational modifications)
- Support custom tissue/cell-type datasets and omics modalities
- Plug-and-play pathway databases (Reactome, KEGG, GO, custom)

See [ARCHITECTURE.md](./ARCHITECTURE.md) for current limitations and refactoring roadmap.
