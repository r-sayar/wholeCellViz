"""
Build multi-compartment Reactome data for cyto_reactome_v2.html.
- Expression summary: ts_blood_celltype_means.tsv
- Reactome pathway membership: Ensembl2Reactome_All_Levels.txt
- Essential gene annotation: data/essential_genes.json (from fetch_essential_genes.py)
- Functionality:
    detect_neut / detect_mono         — fraction of pathway genes detected in ≥10% of cells
    ulm_neut   / ulm_mono             — decoupleR ULM activity scores (t-statistic per sample)
    essential_genes                   — pathway genes that are catalysts/kinases/TFs/metabolic
    detect_essential_neut/mono        — fraction of essential pathway genes detected
"""
import csv, json, re, warnings
from collections import defaultdict
import numpy as np
import pandas as pd
import decoupler as dc

warnings.filterwarnings("ignore")

ROOT = "/Users/rls/Desktop/youtube-videos/transcriptome-go-visualization"

# ── Load essential genes data ─────────────────────────────────────────────────
_ess_path = f"{ROOT}/data/essential_genes.json"
try:
    _ess = json.loads(open(_ess_path).read())
    REACTOME_CATALYSTS  = _ess.get("reactome_catalysts", {})   # pid -> [genes]
    METABOLIC_ESSENTIAL = set(_ess.get("metabolic_essential", []))
    CORE_ESSENTIAL      = set(_ess.get("core_essential", []))
    EC_ENZYMES          = set(_ess.get("ec_enzymes", []))
    KINASES             = set(_ess.get("kinases", []))
    TFS                 = set(_ess.get("tfs", []))
    ANY_ESSENTIAL       = set(_ess.get("any_essential", []))
    print(f"Essential genes loaded: {len(ANY_ESSENTIAL)} in union")
except FileNotFoundError:
    print("WARNING: essential_genes.json not found — run fetch_essential_genes.py first")
    REACTOME_CATALYSTS = {}; METABOLIC_ESSENTIAL = set(); CORE_ESSENTIAL = set()
    EC_ENZYMES = set(); KINASES = set(); TFS = set(); ANY_ESSENTIAL = set()

COMPARTMENTS = [
    ("cytosol",       r"cytosol|cytoplasm"),
    ("nucleus",       r"nucleus|nuclear|nucleolus|nucleoplasm"),
    ("extracellular", r"extracellular"),
    ("er",            r"endoplasmic.reticulum|\bER\b"),
    ("golgi",         r"golgi"),
    ("membrane",      r"plasma.membrane|cell.membrane"),
    ("lysosome",      r"lysosom"),
    ("mitochondria",  r"mitochondri"),
]

# ── 1. Expression data ────────────────────────────────────────────────────────
ensembl2sym = {}
sym_data = {}   # symbol -> (neut_mean, mono_mean, neut_detect, mono_detect)
with open(f"{ROOT}/data/ts_blood_celltype_means.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        sym = row["symbol"]
        ensembl2sym[row["ensembl"]] = sym
        sym_data[sym] = (
            float(row["neutrophil_mean"]),
            float(row["classical_mean"]),
            float(row["neutrophil_detect"]),
            float(row["classical_detect"]),
        )
print(f"Expression genes: {len(sym_data)}")

# ── 1b. Build expression matrix for decoupleR ULM ────────────────────────────
# shape: (2 samples) × (N genes)
all_syms = sorted(sym_data)
expr_mat = pd.DataFrame(
    {
        "neutrophil":         [sym_data[g][0] for g in all_syms],
        "classical_monocyte": [sym_data[g][1] for g in all_syms],
    },
    index=all_syms,
).T   # shape (2, N_genes)
print(f"Expression matrix: {expr_mat.shape[0]} samples × {expr_mat.shape[1]} genes")


def compute_ulm(pid_to_genes):
    """Run decoupleR ULM on all pathways in pid_to_genes.

    Returns dict: pid -> {"neut": t_value, "mono": t_value}.
    Pathways with fewer than 5 expressed genes are omitted (decoupleR min_n=5).
    """
    rows = [
        (pid, gene, 1.0)
        for pid, genes in pid_to_genes.items()
        for gene in genes
        if gene in sym_data
    ]
    if not rows:
        return {}
    net = pd.DataFrame(rows, columns=["source", "target", "weight"])
    net = net[net["target"].isin(expr_mat.columns)]
    if net.empty:
        return {}
    try:
        scores, _ = dc.run_ulm(mat=expr_mat, net=net, verbose=False)
    except Exception as e:
        print(f"  ULM error: {e}")
        return {}
    return {
        pid: {
            "neut": round(float(scores.loc["neutrophil",         pid]), 3),
            "mono": round(float(scores.loc["classical_monocyte", pid]), 3),
        }
        for pid in scores.columns
    }


# ── 2. Reactome pathway membership, bucketed by compartment ──────────────────
pdata = {k: defaultdict(lambda: {"name":"","url":"","all":set(),"expr":set()})
         for k,_ in COMPARTMENTS}
regexes = [(k, re.compile(pat, re.I)) for k,pat in COMPARTMENTS]

with open(f"{ROOT}/data/Ensembl2Reactome_All_Levels.txt") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6: continue
        ensembl, pid, url, pname, _, species = parts[:6]
        if species != "Homo sapiens" or not ensembl.startswith("ENSG"): continue
        for k, rx in regexes:
            if not rx.search(pname): continue
            rec = pdata[k][pid]
            rec["name"] = pname; rec["url"] = url
            rec["all"].add(ensembl)
            sym = ensembl2sym.get(ensembl)
            if sym: rec["expr"].add(sym)

# ── 3. Summarise per compartment ─────────────────────────────────────────────
DETECT_THRESH = 0.10

all_data = {}
for k, _ in COMPARTMENTS:
    print(f"\n{k}: {len(pdata[k])} pathway records...")

    # Compute ULM scores for all pathways in this compartment at once
    pid_to_genes = {pid: list(rec["expr"]) for pid, rec in pdata[k].items() if rec["expr"]}
    ulm_scores = compute_ulm(pid_to_genes)
    print(f"  ULM returned scores for {len(ulm_scores)} pathways")

    results = []
    for pid, rec in pdata[k].items():
        expr_genes = list(rec["expr"])
        if not expr_genes: continue
        n_total = len(rec["all"]); n_expr = len(expr_genes)
        neut = sum(sym_data[g][0] for g in expr_genes)
        mono = sum(sym_data[g][1] for g in expr_genes)
        dn = sum(1 for g in expr_genes if sym_data[g][2] > DETECT_THRESH) / n_expr
        dm = sum(1 for g in expr_genes if sym_data[g][3] > DETECT_THRESH) / n_expr

        ulm = ulm_scores.get(pid, {})

        # Essential gene annotation — intersection with pathway's expressed genes
        catalyst_g  = [g for g in REACTOME_CATALYSTS.get(pid, []) if g in sym_data]
        metabolic_g = [g for g in expr_genes if g in METABOLIC_ESSENTIAL]
        core_g      = [g for g in expr_genes if g in CORE_ESSENTIAL]
        enzyme_g    = [g for g in expr_genes if g in EC_ENZYMES]
        kinase_g    = [g for g in expr_genes if g in KINASES]
        tf_g        = [g for g in expr_genes if g in TFS]

        # Union = any-essential genes expressed in this pathway
        ess_set = sorted(set(catalyst_g) | set(metabolic_g) | set(core_g)
                         | set(enzyme_g) | set(kinase_g) | set(tf_g))
        n_ess = len(ess_set)

        # Detection rates for essential genes only
        if n_ess > 0:
            den = sum(1 for g in ess_set if sym_data[g][2] > DETECT_THRESH) / n_ess
            dem = sum(1 for g in ess_set if sym_data[g][3] > DETECT_THRESH) / n_ess
        else:
            den = dem = 0.0

        results.append({
            "id":          pid,
            "name":        rec["name"],
            "url":         rec["url"],
            "ng_total":    n_total,
            "ng_expr":     n_expr,
            "cyto_frac":   round(n_expr / n_total, 4),
            "neut":        round(neut, 3),
            "mono":        round(mono, 3),
            "detect_neut": round(dn, 4),
            "detect_mono": round(dm, 4),
            "ulm_neut":    ulm.get("neut", None),
            "ulm_mono":    ulm.get("mono", None),
            "genes":       sorted(expr_genes),
            # Essential gene breakdown
            "catalyst_genes":   catalyst_g,
            "metabolic_genes":  metabolic_g,
            "core_ess_genes":   core_g,
            "enzyme_genes":     enzyme_g,
            "kinase_genes":     kinase_g,
            "tf_genes":         tf_g,
            "essential_genes":  ess_set,   # union
            "n_essential":      n_ess,
            "detect_ess_neut":  round(den, 4),
            "detect_ess_mono":  round(dem, 4),
        })

    results.sort(key=lambda x: -(x["mono"] + x["neut"]))
    all_data[k] = results

    # Sanity-check ranges
    ulm_n_vals = [r["ulm_neut"] for r in results if r["ulm_neut"] is not None]
    ulm_m_vals = [r["ulm_mono"] for r in results if r["ulm_mono"] is not None]
    detect_n   = [r["detect_neut"] for r in results]
    detect_m   = [r["detect_mono"] for r in results]
    print(f"  {len(results)} pathways.")
    print(f"    detect_neut: [{min(detect_n):.2f}, {max(detect_n):.2f}]  "
          f"detect_mono: [{min(detect_m):.2f}, {max(detect_m):.2f}]")
    if ulm_n_vals:
        print(f"    ulm_neut:    [{min(ulm_n_vals):.3f}, {max(ulm_n_vals):.3f}]  "
              f"ulm_mono: [{min(ulm_m_vals):.3f}, {max(ulm_m_vals):.3f}]")
    else:
        print(f"    ulm_neut/mono: no scores (all pathways below min_n=5)")

out = f"{ROOT}/results/cyto_reactome_data.js"
with open(out, "w") as f:
    f.write("const COMPARTMENT_DATA = " + json.dumps(all_data, indent=2) + ";\n")
print(f"\nWritten: {out}")
