#!/usr/bin/env python3
"""
One-time prep: genome locus for each Tabula Sapiens mito gene.

Inputs (downloaded into /tmp/go_build):
  - Homo_sapiens.gene_info.gz   : GeneID, Symbol, chromosome, map_location (cytoband)
  - cytoBand.txt.gz (hg38)      : chr \t start \t end \t band \t stain

Outputs (committed into data/):
  - data/gene_locus.tsv  : symbol \t chr \t band \t mb   (band-midpoint Mb)
  - data/chrom_sizes.tsv : chr \t mb                      (for the ideogram)

mtDNA-encoded genes (chromosome "MT") are kept as their own tiny chromosome —
they are the 13 OXPHOS subunits transcribed from the mitochondrial genome.
"""

import csv, gzip, json, os, re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
GI   = "/tmp/go_build/Homo_sapiens.gene_info.gz"
CB   = "/tmp/go_build/cytoBand.txt.gz"

# ----- TS mito gene universe + entrez -----
ts_genes = set()
with open(os.path.join(DATA, "tabula_sapiens_mito_expr.tsv")) as fh:
    r = csv.reader(fh, delimiter="\t"); next(r)
    for row in r:
        if row and row[0]:
            ts_genes.add(row[0])
sym2entrez = json.load(open(os.path.join(DATA, "sym2entrez.json")))
entrez_want = {str(sym2entrez[g]): g for g in ts_genes if g in sym2entrez}

# ----- cytoBand: (chr, band) -> (start,end) ; chrom max length -----
band_bp = {}
chrom_end = {}
with gzip.open(CB, "rt") as fh:
    for line in fh:
        c, s, e, band, _ = line.rstrip("\n").split("\t")
        if not c.startswith("chr"):
            continue
        cc = c[3:]
        band_bp[(cc, band)] = (int(s), int(e))
        chrom_end[cc] = max(chrom_end.get(cc, 0), int(e))
# mitochondrial chromosome is ~16.6 kb; give it a token length so it draws
chrom_end["MT"] = 16569

def band_first(maploc):
    """First cytoband token from an NCBI map_location string."""
    if not maploc or maploc in ("-", ""):
        return None
    m = re.match(r"(?:\d+|X|Y|MT)\s*([pq][\d.]+)", maploc.split("-")[0].strip())
    return m.group(1) if m else None

def mb_of(chrom, band):
    bp = band_bp.get((chrom, band))
    if bp:
        return round((bp[0] + bp[1]) / 2 / 1e6, 3)
    end = chrom_end.get(chrom)
    return round(end / 2 / 1e6, 3) if end else None

# ----- gene_info: assign chrom + band + mb -----
rows = []
seen = set()
with gzip.open(GI, "rt") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    header = next(rdr)
    for r in rdr:
        gid, sym, chrom, maploc = r[1], r[2], r[6], r[7]
        g = entrez_want.get(gid) or (sym if sym in ts_genes else None)
        if not g or g in seen:
            continue
        chrom = chrom.split("|")[0].strip()
        if chrom not in chrom_end:          # skip unplaced / scaffolds
            continue
        band = band_first(maploc) or ""
        mb = 0.008 if chrom == "MT" else mb_of(chrom, band)
        if mb is None:
            continue
        rows.append((g, chrom, band, mb))
        seen.add(g)

rows.sort(key=lambda x: (x[1], x[3]))
with open(os.path.join(DATA, "gene_locus.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["symbol", "chr", "band", "mb"])
    w.writerows(rows)

ORDER = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
with open(os.path.join(DATA, "chrom_sizes.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["chr", "mb"])
    for c in ORDER:
        if c in chrom_end:
            w.writerow([c, round(chrom_end[c] / 1e6, 3)])

placed = len(rows)
missing = sorted(ts_genes - seen)
print(f"placed {placed}/{len(ts_genes)} mito genes on the genome")
print(f"unplaced ({len(missing)}): {', '.join(missing[:20])}{' ...' if len(missing) > 20 else ''}")
from collections import Counter
print("by chrom:", dict(sorted(Counter(c for _, c, _, _ in rows).items(),
                                key=lambda kv: ORDER.index(kv[0]))))
