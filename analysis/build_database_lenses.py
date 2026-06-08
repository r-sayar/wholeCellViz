#!/usr/bin/env python3
"""
Build results/database_lenses.html — "Same data, many lenses".

Takes the SAME Tabula Sapiens mitochondrial gene set and renders how each
pathway/annotation database would organize it, so the differences in
organizing *vocabulary* and *structure* are directly visible side-by-side.

Lens data sources (honest provenance):
  - MitoCarta lens  : full per-gene `>`-delimited MitoPathways  (data/mitocarta3.tsv)        REAL, per-gene
  - Reactome lens   : nested group->subgroup->pathway w/ gene counts (data/reactome_mito_groups.tsv) REAL, structure
  - GO / KEGG / MSigDB / WikiPathways lenses:
        the shared OXPHOS + TCA "backbone" genes (derived from MitoCarta complex
        annotations) re-expressed in each database's published vocabulary.
        Genes & expression are REAL Tabula Sapiens; the unit *names* are the
        canonical published term names for that backbone.

All Tabula Sapiens expression is REAL (mean across the 17 cell types).
"""

import csv, json, math, os, statistics
from collections import defaultdict, OrderedDict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT  = os.path.join(ROOT, "results", "database_lenses.html")

# ----------------------------------------------------------------------------
# 1. Tabula Sapiens expression  ->  gene -> {mean, top cell type}
# ----------------------------------------------------------------------------
ts_mean, ts_top = {}, {}
with open(os.path.join(DATA, "tabula_sapiens_mito_expr.tsv")) as fh:
    rdr = csv.reader(fh, delimiter="\t")
    header = next(rdr)
    cell_types = header[1:]
    for row in rdr:
        if not row or not row[0]:
            continue
        g = row[0]
        vals = [float(x) for x in row[1:]]
        ts_mean[g] = statistics.fmean(vals)
        ts_top[g] = cell_types[max(range(len(vals)), key=lambda i: vals[i])]

# log-ish color scale shared by every lens
_mx = max(ts_mean.values()) if ts_mean else 1.0
def expr_norm(g):
    v = ts_mean.get(g)
    if v is None:
        return None
    return math.log1p(v) / math.log1p(_mx)

# ----------------------------------------------------------------------------
# 2. MitoCarta  ->  full per-gene path tree  +  complex/TCA backbone derivation
# ----------------------------------------------------------------------------
mito_paths = {}          # gene -> list[list[str]]   (each path is `>`-split)
complex_of = {}          # gene -> "Complex I".."Complex V"
in_tca = set()

with open(os.path.join(DATA, "mitocarta3.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:
        g = row["Symbol"]
        raw = row.get("MitoPathways", "") or ""
        if raw in ("", "0", "0.0"):
            continue
        paths = []
        for chunk in raw.split("|"):
            parts = [p.strip() for p in chunk.split(">") if p.strip()]
            if parts:
                paths.append(parts)
                if parts[0] == "OXPHOS" and len(parts) > 1 and parts[1].startswith("Complex "):
                    complex_of[g] = parts[1]            # Complex I..V
                if "TCA cycle" in chunk:
                    in_tca.add(g)
        if paths:
            mito_paths[g] = paths

# Only keep genes that are also measured in Tabula Sapiens (apples to apples)
mito_genes_in_ts = [g for g in mito_paths if g in ts_mean]

# Build MitoCarta nested tree from the `>` paths, restricted to TS-measured genes
def nested():
    return defaultdict(nested)
mito_tree = nested()
for g in mito_genes_in_ts:
    for path in mito_paths[g]:
        node = mito_tree
        for part in path:
            node = node[part]
        node.setdefault("__genes__", set())
        if isinstance(node["__genes__"], set):
            node["__genes__"].add(g)

def tree_to_obj(node):
    obj = {"children": {}, "genes": []}
    for k, v in node.items():
        if k == "__genes__":
            obj["genes"] = sorted(v)
        else:
            obj["children"][k] = tree_to_obj(v)
    return obj

mito_obj = {k: tree_to_obj(v) for k, v in mito_tree.items()}

# ----------------------------------------------------------------------------
# 3. Reactome  ->  nested group -> subgroup -> pathway (counts + mean expression)
# ----------------------------------------------------------------------------
reactome = OrderedDict()   # group -> subgroup -> list[[pathway, n_genes, pid]]
needed_pids = set()
with open(os.path.join(DATA, "reactome_mito_groups.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:
        grp = row["group_name"]
        sub = row["subgroup_name"]
        pw  = row["pathway_name"]
        pid = row["reactome_id"]
        try:
            n = int(float(row["n_genes"]))
        except (ValueError, KeyError):
            n = 0
        needed_pids.add(pid)
        reactome.setdefault(grp, OrderedDict()).setdefault(sub, [])
        reactome[grp][sub].append([pw, n, pid])

# Per-pathway expression: map Reactome's Entrez members -> symbols -> TS mean expr.
with open(os.path.join(DATA, "sym2entrez.json")) as fh:
    sym2entrez = json.load(fh)
entrez2sym = {str(e): s for s, e in sym2entrez.items()}

pid_syms = defaultdict(set)   # pathway id -> set of TS-measured mito symbols in it
pid_all  = defaultdict(set)   # pathway id -> set of ALL Reactome member entrez ids
with open(os.path.join(DATA, "reactome_gene2pathway.txt")) as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6 or parts[5] != "Homo sapiens":
            continue
        pid = parts[1]
        if pid not in needed_pids:
            continue
        pid_all[pid].add(parts[0])
        sym = entrez2sym.get(parts[0])
        if sym and sym in ts_mean:
            pid_syms[pid].add(sym)

# Mito-specificity: fraction of a pathway's total genes that are our mito genes.
# ~1.0 => "core" mito pathway (e.g. Complex I biogenesis); ~0.0 => "shared"
# pathway where a few multifunctional mito genes leak into a large non-mito set
# (e.g. Muscle contraction, Death Receptor Signaling).
def pid_total(pid):
    return len(pid_all.get(pid, ()))

def pid_expr(pid):
    syms = pid_syms.get(pid)
    if not syms:
        return None
    vals = [expr_norm(s) for s in syms if expr_norm(s) is not None]
    return round(statistics.fmean(vals), 4) if vals else None

# reactome_obj pathway entries: [pathway, n_genes, expr_norm_or_null, total_genes]
# total_genes is the pathway's full Reactome size; the lens computes
# specificity = n_genes / total_genes to separate core vs shared pathways.
reactome_obj = {
    grp: {sub: [[pw, n, pid_expr(pid), pid_total(pid)] for (pw, n, pid) in pws]
          for sub, pws in subs.items()}
    for grp, subs in reactome.items()
}

# ----------------------------------------------------------------------------
# 4. Shared OXPHOS + TCA backbone  ->  re-expressed in each DB's vocabulary
# ----------------------------------------------------------------------------
# Backbone = TS-measured genes that MitoCarta assigns to an OXPHOS complex or TCA.
complex_genes = defaultdict(list)   # "Complex I" -> [genes]
for g in mito_genes_in_ts:
    if g in complex_of:
        complex_genes[complex_of[g]].append(g)
tca_genes = sorted(g for g in mito_genes_in_ts if g in in_tca)

for k in complex_genes:
    complex_genes[k] = sorted(complex_genes[k])

ROMAN = ["Complex I", "Complex II", "Complex III", "Complex IV", "Complex V"]

# --- KEGG: REAL gene->pathway / gene->module mappings (KEGG REST API) --------
# Unlike the GO/MSigDB/WikiPathways lenses, KEGG places the FULL Tabula Sapiens
# mito gene set into KEGG's own pathway maps + numbered modules, organized by
# KEGG's published BRITE category hierarchy (Metabolism / Human Diseases / ...).
ts_entrez = {str(sym2entrez[g]): g for g in ts_mean if g in sym2entrez}

# BRITE: 5-digit pathway id -> (category A, subcategory B, pathway name)
kegg_cat = {}
_A = _B = None
with open(os.path.join(DATA, "kegg_pathway_brite.txt")) as fh:
    for line in fh:
        if not line.strip() or line[0] not in "ABC":
            continue
        tag, rest = line[0], line[1:].strip()
        if tag == "A":
            _A = rest
        elif tag == "B":
            _B = rest
        elif tag == "C":
            toks = rest.split(None, 1)
            if toks and toks[0].isdigit():
                kegg_cat[toks[0]] = (_A, _B, toks[1] if len(toks) > 1 else toks[0])

# gene -> KEGG pathway, restricted to Tabula Sapiens mito genes
kegg_path_genes = defaultdict(set)
with open(os.path.join(DATA, "kegg_gene2pathway.txt")) as fh:
    for line in fh:
        gid, pid = line.rstrip("\n").split("\t")
        e = gid.split(":")[1]
        if e in ts_entrez:
            kegg_path_genes[pid.split(":")[1]].add(ts_entrez[e])

# gene -> KEGG module (numbered functional units)
kegg_mod_name = {}
with open(os.path.join(DATA, "kegg_module_names.txt")) as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t", 1)
        if len(parts) == 2:
            kegg_mod_name[parts[0]] = parts[1]
kegg_mod_genes = defaultdict(set)
with open(os.path.join(DATA, "kegg_gene2module.txt")) as fh:
    for line in fh:
        gid, mid = line.rstrip("\n").split("\t")
        e = gid.split(":")[1]
        if e in ts_entrez:
            m = mid.split(":")[1].replace("hsa_", "")
            kegg_mod_genes[m].add(ts_entrez[e])

# Build KEGG nested tree: category -> subcategory -> "hsaXXXXX · name" -> genes
kegg_tree = nested()
for p, genes in kegg_path_genes.items():
    five = p[3:]
    A, B, name = kegg_cat.get(five, ("(uncategorized)", "(uncategorized)", p))
    node = kegg_tree[A][B][f"hsa{five} · {name}"]
    node.setdefault("__genes__", set())
    if isinstance(node["__genes__"], set):
        node["__genes__"].update(genes)
# Modules as their own clearly-labelled branch (KEGG's reusable functional units)
for m, genes in sorted(kegg_mod_genes.items()):
    node = kegg_tree["⊕ Modules (functional units)"]["Numbered modules (M)"][
        f"{m} · {kegg_mod_name.get(m, '')}"]
    node.setdefault("__genes__", set())
    if isinstance(node["__genes__"], set):
        node["__genes__"].update(genes)

kegg = {A: tree_to_obj(v) for A, v in kegg_tree.items()}

kegg_n_pathways = len(kegg_path_genes)
kegg_n_genes = len(set().union(*kegg_path_genes.values())) if kegg_path_genes else 0
kegg_n_modules = len(kegg_mod_genes)
kegg_n_cats = len([k for k in kegg_tree if not k.startswith("⊕")])

# --- GO: real GO-Slim Generic over the FULL Tabula Sapiens mito gene set -----
# Built one-time by analysis/build_go_slim_data.py from go-basic.obo + NCBI
# gene2go: each gene is rolled up (map2slim) to every goslim_generic ancestor
# of its annotations. This is the exhaustive *high-level* view — every broad GO
# category our genes touch — split across the three ontology aspects, not the
# hand-picked OXPHOS/TCA backbone.
ASPECT_LABEL = {"CC": "Cellular Component (CC)",
                "BP": "Biological Process (BP)",
                "MF": "Molecular Function (MF)"}

go_slim_genes = defaultdict(list)        # go_id -> [TS symbols]
with open(os.path.join(DATA, "go_gene2slim.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:
        if row["symbol"] in ts_mean:
            go_slim_genes[row["go_id"]].append(row["symbol"])

go = {ASPECT_LABEL["CC"]: [], ASPECT_LABEL["BP"]: [], ASPECT_LABEL["MF"]: []}
with open(os.path.join(DATA, "go_slim_generic.tsv")) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for row in rdr:                       # file is pre-sorted: aspect, n desc
        label = ASPECT_LABEL.get(row["aspect"])
        genes = sorted(go_slim_genes.get(row["go_id"], []))
        if label and genes:
            go[label].append({"unit": f"{row['go_id']} {row['name']}", "genes": genes})

go_n_terms = sum(len(v) for v in go.values())
go_n_genes = len({g for v in go.values() for u in v for g in u["genes"]})

# --- MSigDB Hallmark: REAL 50-set collection (Enrichr MSigDB_Hallmark_2020) -
# Every Hallmark set the Tabula Sapiens mito genes fall into, with real member
# genes — not just OXPHOS. Shows how Hallmark's coarse flat signatures cross-cut
# mitochondrial biology (Adipogenesis, Fatty-acid metabolism, Peroxisome, ...).
import re

def hallmark_id(name):
    fix = {"Pperoxisome": "Peroxisome", "heme Metabolism": "Heme Metabolism"}
    n = fix.get(name.strip(), name.strip())
    return "HALLMARK_" + re.sub(r"[^A-Za-z0-9]+", "_", n).strip("_").upper()

hallmark_sets = []
with open(os.path.join(DATA, "msigdb_hallmark.gmt")) as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if not parts or not parts[0]:
            continue
        members = {g for g in parts[2:] if g}
        inter = sorted(g for g in members if g in ts_mean)
        if inter:
            hallmark_sets.append({"unit": hallmark_id(parts[0]),
                                  "n_set": len(members), "genes": inter})
hallmark_sets.sort(key=lambda s: -len(s["genes"]))
msigdb = {"sets": hallmark_sets}
msigdb_n_sets = len(hallmark_sets)
msigdb_n_genes = len(set().union(*[set(s["genes"]) for s in hallmark_sets])) if hallmark_sets else 0

# --- WikiPathways: flat, diagram-titled -------------------------------------
wikipathways = {
    "Flat community pathways": [
        {"unit": "WP111 — Electron Transport Chain (OXPHOS)",
         "genes": sorted(sum((complex_genes.get(c, []) for c in ROMAN), []))},
        {"unit": "WP78 — TCA Cycle (Krebs cycle)", "genes": tca_genes},
    ],
}

# ----------------------------------------------------------------------------
# 5. Assemble payload
# ----------------------------------------------------------------------------
def expr_map(genes):
    return {g: round(expr_norm(g), 4) for g in genes if expr_norm(g) is not None}

backbone_all = sorted(set(sum((complex_genes.get(c, []) for c in ROMAN), []) + tca_genes))

payload = {
    "cell_types": cell_types,
    "n_ts_genes": len(ts_mean),
    "n_mito_in_ts": len(mito_genes_in_ts),
    "backbone": {
        "genes": backbone_all,
        "complex_of": {g: complex_of.get(g, "") for g in backbone_all},
        "tca": sorted(tca_genes),
    },
    "expr": {g: round(expr_norm(g), 4) for g in ts_mean if expr_norm(g) is not None},
    "top_cell": {g: ts_top[g] for g in backbone_all},
    "mitocarta": mito_obj,
    "reactome": reactome_obj,
    "kegg": kegg,
    "go": go,
    "msigdb": msigdb,
    "wikipathways": wikipathways,
}

# unit counts for the header badges
reactome_top = len(reactome_obj)
reactome_leaves = sum(len(pws) for subs in reactome_obj.values() for pws in subs.values())
mito_top = len(mito_obj)

print(f"TS genes: {len(ts_mean)} | mito-in-TS: {len(mito_genes_in_ts)} | backbone: {len(backbone_all)}")
print(f"Reactome top groups: {reactome_top} | leaf pathways: {reactome_leaves}")
print(f"MitoCarta top branches: {mito_top}")
print(f"KEGG (REAL): {kegg_n_genes} genes in {kegg_n_pathways} pathways, "
      f"{kegg_n_cats} BRITE categories, {kegg_n_modules} modules")
print(f"MSigDB Hallmark (REAL): {msigdb_n_genes} genes across {msigdb_n_sets} sets")
print(f"GO-Slim Generic (REAL): {go_n_genes} genes across {go_n_terms} high-level categories "
      f"(CC {len(go[ASPECT_LABEL['CC']])} / BP {len(go[ASPECT_LABEL['BP']])} / MF {len(go[ASPECT_LABEL['MF']])})")
for c in ROMAN:
    print(f"  {c}: {len(complex_genes.get(c, []))} genes")
print(f"  TCA: {len(tca_genes)} genes")

# ----------------------------------------------------------------------------
# 6. Render HTML  (template lives in build_database_lenses_template.py)
# ----------------------------------------------------------------------------
from build_database_lenses_template import render
html = render(payload, dict(
    reactome_top=reactome_top, reactome_leaves=reactome_leaves, mito_top=mito_top,
    backbone_n=len(backbone_all), mito_in_ts=len(mito_genes_in_ts),
    kegg_pathways=kegg_n_pathways, kegg_genes=kegg_n_genes,
    kegg_cats=kegg_n_cats, kegg_modules=kegg_n_modules,
    msigdb_sets=msigdb_n_sets, msigdb_genes=msigdb_n_genes,
    go_terms=go_n_terms, go_genes=go_n_genes,
))
with open(OUT, "w") as fh:
    fh.write(html)
print("wrote", OUT, f"({os.path.getsize(OUT)//1024} KB)")
