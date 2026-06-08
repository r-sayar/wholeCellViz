"""
Shared library for building *honest* (counted-once) nested treemaps and their
*flat* (double-counted) counterparts, used by Levels 3, 3.5 and 4 of
results/transcriptome_multilevel_viz.html.

The core problem this solves: a gene annotated to k pathways/compartments
donates its full RNA to all k tiles under naive ("flat") counting, so tiles sum
to more RNA than exists and the most-annotated systems (e.g. OXPHOS) look
inflated. Counting each gene once — via a single primary parent (k==1) or 1/k
fractional splitting — makes tile areas real fractions of total RNA, and makes
a parent equal the sum of its children.

Conventions
-----------
- ``gene_paths``: dict ``{gene -> [path, ...]}`` where each *path* is a tuple of
  segment names from the root down to a leaf, e.g. ``("OXPHOS","Complex I","CI subunits")``.
- ``rna``: dict ``{gene -> {cell -> float}}``.
- ``cells``: tuple of cell-type keys, e.g. ``("neutrophil","monocyte")``.

A gene with a single-element path list (one primary parent) is the k==1 case and
conserves trivially; a gene with several paths is split 1/k.
"""
from collections import defaultdict


def _root(path):
    return path[0]


def detect_rollup_leaves(gene_paths, threshold=0.7):
    """Shallow catch-all leaves whose genes mostly also live in a DEEPER leaf of
    the SAME root (e.g. 'OXPHOS > OXPHOS subunits' vs 'OXPHOS > Complex I > CI
    subunits'). Returns the set of such path-tuples."""
    leaf_genes = defaultdict(set)
    for sym, paths in gene_paths.items():
        for p in paths:
            leaf_genes[p].add(sym)
    rollup = set()
    for p, genes in leaf_genes.items():
        deeper = set()
        for q, gq in leaf_genes.items():
            if q is p:
                continue
            if len(q) > len(p) and _root(q) == _root(p):
                deeper |= gq
        if genes and len(genes & deeper) / len(genes) >= threshold:
            rollup.add(p)
    return rollup


def dedup_gene_leaves(gene_paths, rollup):
    """Drop a gene's claim on a roll-up leaf when a deeper same-root leaf also
    claims it, so each gene lands in its most-specific leaf per root.
    Returns ``{gene -> set(path)}``."""
    gene_leaves = defaultdict(set)
    for sym, paths in gene_paths.items():
        ps = set(paths)
        for p in ps:
            if p in rollup and any(len(q) > len(p) and _root(q) == _root(p) for q in ps):
                continue
            gene_leaves[sym].add(p)
    return gene_leaves


def leaf_values_honest(gene_paths, rna, cells, dedup=True):
    """Counted-once leaf values: optional roll-up dedup, then 1/k splitting.
    Returns ``(leaf_val, gene_leaves, k)``."""
    rollup = detect_rollup_leaves(gene_paths) if dedup else set()
    gene_leaves = dedup_gene_leaves(gene_paths, rollup) if dedup else {
        g: set(ps) for g, ps in gene_paths.items()
    }
    k = {g: len(ls) for g, ls in gene_leaves.items()}
    leaf_val = defaultdict(lambda: {c: 0.0 for c in cells})
    for sym, leaves in gene_leaves.items():
        if sym not in rna:
            continue
        for p in leaves:
            for c in cells:
                leaf_val[p][c] += rna[sym][c] / k[sym]
    return leaf_val, gene_leaves, k


def leaf_values_flat(gene_paths, rna, cells):
    """Double-counted leaf values: every gene donates its FULL RNA to every leaf
    path it lists (no dedup, no 1/k). This is the 'before' picture. Returns
    ``leaf_val`` keyed by the same leaf-path set as the honest build."""
    leaf_val = defaultdict(lambda: {c: 0.0 for c in cells})
    for sym, paths in gene_paths.items():
        if sym not in rna:
            continue
        for p in set(paths):
            for c in cells:
                leaf_val[p][c] += rna[sym][c]
    return leaf_val


def total_rna(gene_paths, rna, cells):
    """Total RNA of genes that have >=1 path and an RNA record (the conservation
    reference: an honest build's leaves should sum to exactly this)."""
    return {c: sum(rna[g][c] for g in gene_paths if g in rna) for c in cells}


def conservation_ratios(leaf_val, ref_total, cells):
    """``{cell -> (Σleaves)/(ref_total)}`` — ~1.0 for an honest build."""
    out = {}
    for c in cells:
        s = sum(v[c] for v in leaf_val.values())
        out[c] = s / ref_total[c] if ref_total[c] else float('nan')
    return out


def assert_conservation(leaf_val, ref_total, cells, tol=1e-6, label=""):
    """Raise loudly if an honest build silently reintroduced a double-count."""
    r = conservation_ratios(leaf_val, ref_total, cells)
    for c in cells:
        assert abs(r[c] - 1.0) <= tol, (
            f"conservation broken{(' for '+label) if label else ''} [{c}]: "
            f"Σleaves/totalRNA = {r[c]:.6f} (expected 1.0 ± {tol})"
        )
    return r


def build_tree(leaf_val, cells, root_name, round_to=4):
    """Build a nested ``{name, children|val}`` hierarchy for d3.hierarchy() from a
    ``{path -> {cell -> val}}`` map. Genes annotated directly to an internal node
    become a synthetic '<name> (other)' leaf so values are not lost."""
    root_node = {'name': root_name, 'children': {}, 'val': None}
    for p, val in leaf_val.items():
        cur = root_node
        for seg in p:
            ch = cur['children']
            if seg not in ch:
                ch[seg] = {'name': seg, 'children': {}, 'val': None}
            cur = ch[seg]
        cur['val'] = {c: round(val[c], round_to) for c in cells}

    def finalize(node):
        kids = list(node['children'].values())
        out = {'name': node['name']}
        if kids:
            children = [finalize(k) for k in kids]
            if node['val'] is not None:
                children.append({'name': node['name'] + ' (other)', 'val': node['val']})
            out['children'] = children
        elif node['val'] is not None:
            out['val'] = node['val']
        return out

    return finalize(root_node)


def remap_tree_values(ref_tree, leaf_val, cells, round_to=4):
    """Return a copy of ``ref_tree`` (same skeleton and child order) with every
    leaf value replaced by the ``leaf_val[path]`` lookup. Used to derive the flat
    tree from the honest tree so a flat<->honest toggle resizes tiles in place
    instead of reshuffling them. A synthetic '<name> (other)' leaf maps to its
    parent node's path; root name is excluded from path keys."""
    def copy_node(node, node_path):
        out = {'name': node['name']}
        if 'children' in node:
            kids = []
            for ch in node['children']:
                cn = ch['name']
                if 'children' in ch:
                    kids.append(copy_node(ch, node_path + (cn,)))
                else:
                    key = node_path if cn.endswith(' (other)') else node_path + (cn,)
                    v = leaf_val.get(key, {c: 0.0 for c in cells})
                    kids.append({'name': cn, 'val': {c: round(v[c], round_to) for c in cells}})
            out['children'] = kids
        else:
            key = node_path
            v = leaf_val.get(key, {c: 0.0 for c in cells})
            out['val'] = {c: round(v[c], round_to) for c in cells}
        return out

    return copy_node(ref_tree, ())
