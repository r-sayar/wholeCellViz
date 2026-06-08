#!/usr/bin/env python3
"""
One-time prep: build a real gene -> GO-Slim-Generic mapping for the Database
Lenses GO lens.

Inputs (downloaded into /tmp/go_build by the caller):
  - go-basic.obo                  : GO DAG + which terms carry `subset: goslim_generic`
  - gene2go_human.tsv             : Entrez GeneID \t GO_ID \t Category  (tax 9606)

Outputs (small, committed into data/):
  - data/go_slim_generic.tsv      : go_id \t aspect(CC/BP/MF) \t name \t n_ts_genes
  - data/go_gene2slim.tsv         : symbol \t go_id   (TS mito genes only)

map2slim logic: a gene annotated to term T is assigned to every GO-Slim-Generic
term that is an is_a / part_of ancestor of T (or T itself if it is a slim term).
The three ontology roots are excluded (they would trivially capture everything).
This yields an *exhaustive high-level* view: every broad category a gene touches.
"""

import csv, json, os, collections

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OBO  = "/tmp/go_build/go-basic.obo"
G2G  = "/tmp/go_build/gene2go_human.tsv"

ROOTS = {"GO:0008150", "GO:0005575", "GO:0003674"}  # BP, CC, MF roots
ASPECT = {"biological_process": "BP", "cellular_component": "CC",
          "molecular_function": "MF"}

# ----------------------------------------------------------------------------
# 1. TS mito gene universe  +  symbol<->entrez
# ----------------------------------------------------------------------------
ts_genes = set()
with open(os.path.join(DATA, "tabula_sapiens_mito_expr.tsv")) as fh:
    rdr = csv.reader(fh, delimiter="\t")
    next(rdr)
    for row in rdr:
        if row and row[0]:
            ts_genes.add(row[0])

with open(os.path.join(DATA, "sym2entrez.json")) as fh:
    sym2entrez = json.load(fh)
entrez2sym = {str(sym2entrez[g]): g for g in ts_genes if g in sym2entrez}
ts_entrez = set(entrez2sym)

# ----------------------------------------------------------------------------
# 2. Parse go-basic.obo  ->  parents (is_a + part_of), slim set, names, aspects
# ----------------------------------------------------------------------------
parents = collections.defaultdict(set)   # term -> set(parent terms)
name, namespace, slim = {}, {}, set()
alt2primary = {}

cur = None
in_term = False
fields = {}

def flush(f):
    if not f or "id" not in f or f.get("is_obsolete"):
        return
    tid = f["id"]
    name[tid] = f.get("name", tid)
    namespace[tid] = f.get("namespace", "")
    for p in f.get("is_a", []):
        parents[tid].add(p)
    for p in f.get("part_of", []):
        parents[tid].add(p)
    for a in f.get("alt_id", []):
        alt2primary[a] = tid
    if "goslim_generic" in f.get("subsets", set()):
        slim.add(tid)

with open(OBO) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line == "[Term]":
            flush(fields)
            fields = {"is_a": [], "part_of": [], "alt_id": [], "subsets": set()}
            in_term = True
            continue
        if line.startswith("["):  # [Typedef] etc — stop collecting term fields
            flush(fields)
            fields = {}
            in_term = False
            continue
        if not in_term or ":" not in line:
            continue
        key, _, val = line.partition(": ")
        val = val.strip()
        if key == "id":
            fields["id"] = val
        elif key == "name":
            fields["name"] = val
        elif key == "namespace":
            fields["namespace"] = val
        elif key == "is_obsolete" and val == "true":
            fields["is_obsolete"] = True
        elif key == "alt_id":
            fields["alt_id"].append(val)
        elif key == "is_a":
            fields["is_a"].append(val.split(" ! ")[0].strip())
        elif key == "relationship":
            toks = val.split()
            if len(toks) >= 2 and toks[0] == "part_of":
                fields["part_of"].append(toks[1])
        elif key == "subset":
            fields["subsets"].add(val)
flush(fields)

slim -= ROOTS
print(f"obo: {len(name)} terms | {len(slim)} goslim_generic terms (roots dropped)")

# depth = longest path to a root (more specific term => larger depth)
_depth = {}
def depth(t):
    if t in _depth:
        return _depth[t]
    _depth[t] = 0  # guard against cycles
    ps = parents.get(t)
    _depth[t] = 1 + max((depth(p) for p in ps), default=0) if ps else 0
    return _depth[t]

# ----------------------------------------------------------------------------
# 3. Ancestor closure -> nearest slim mapping (cached per annotated term)
# ----------------------------------------------------------------------------
_anc_slim = {}
def slim_ancestors(t):
    """All slim terms among t and its is_a/part_of ancestors."""
    if t in _anc_slim:
        return _anc_slim[t]
    seen, stack, hits = set(), [t], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n in slim:
            hits.add(n)
        stack.extend(parents.get(n, ()))
    _anc_slim[t] = hits
    return hits

# ----------------------------------------------------------------------------
# 4. gene2go (human) -> per TS gene slim terms
# ----------------------------------------------------------------------------
gene2slim = collections.defaultdict(set)   # symbol -> set(slim go_id)
slim_genes = collections.defaultdict(set)  # slim go_id -> set(symbol)

with open(G2G) as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        gid, go = parts[0], parts[1]
        if gid not in ts_entrez:
            continue
        go = alt2primary.get(go, go)
        sym = entrez2sym[gid]
        for s in slim_ancestors(go):
            gene2slim[sym].add(s)
            slim_genes[s].add(sym)

# ----------------------------------------------------------------------------
# 5. Write small data files
# ----------------------------------------------------------------------------
slim_rows = []
for s, genes in slim_genes.items():
    asp = ASPECT.get(namespace.get(s, ""), "")
    if not asp:
        continue
    slim_rows.append((s, asp, name.get(s, s), len(genes)))
slim_rows.sort(key=lambda r: (r[1], -r[3], r[0]))

with open(os.path.join(DATA, "go_slim_generic.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["go_id", "aspect", "name", "n_ts_genes"])
    w.writerows(slim_rows)

with open(os.path.join(DATA, "go_gene2slim.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["symbol", "go_id"])
    for sym in sorted(gene2slim):
        for s in sorted(gene2slim[sym]):
            w.writerow([sym, s])

# ----------------------------------------------------------------------------
# 6. Near-disjoint PRIMARY category: per gene per aspect, the single most-
#    specific (deepest in the DAG) slim term. Collapses the nested overlap into
#    ~disjoint buckets (a gene in organelle>mitochondrion lands on mitochondrion).
# ----------------------------------------------------------------------------
prim_rows = []
prim_counts = collections.Counter()
for sym in sorted(gene2slim):
    by_aspect = collections.defaultdict(list)
    for s in gene2slim[sym]:
        asp = ASPECT.get(namespace.get(s, ""))
        if asp:
            by_aspect[asp].append(s)
    for asp, terms in by_aspect.items():
        # deepest term wins; ties -> fewer member genes (more specific) -> id
        best = max(terms, key=lambda s: (depth(s), -len(slim_genes[s]), s))
        prim_rows.append((sym, asp, best, name.get(best, best)))
        prim_counts[(asp, best)] += 1

with open(os.path.join(DATA, "go_gene_primary.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["symbol", "aspect", "go_id", "name"])
    w.writerows(prim_rows)

n_by_aspect = collections.Counter(r[1] for r in slim_rows)
print(f"TS genes mapped: {len(gene2slim)}/{len(ts_entrez)} (entrez-matched)")
print(f"slim categories used: {len(slim_rows)}  {dict(n_by_aspect)}")
n_prim = {a: len({b for (aa, b) in prim_counts if aa == a}) for a in ("CC", "BP", "MF")}
print(f"primary (near-disjoint) categories per aspect: {n_prim}")
print("wrote data/go_slim_generic.tsv, data/go_gene2slim.tsv, data/go_gene_primary.tsv")
