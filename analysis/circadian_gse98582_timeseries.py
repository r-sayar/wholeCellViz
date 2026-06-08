"""
Compute REAL daytime pathway-activity time-series for the clock-face viz
(results/prototype_clock_face.html) from the GSE98582 Affymetrix microarray.

Dataset: GSE98582 (Uyhelji et al. 2018, BMC Genomics, PMID 29739334)
  "Exploring gene expression biomarker candidates for neurobehavioral
   impairment from total sleep deprivation."
  Platform GPL6244 ([HuGene-1_0-st] Affymetrix Human Gene 1.0 ST), whole blood,
  RMA-normalized log2 expression. 555 samples, 17 subjects.

CLOCK-TIME MAPPING (the crux) -- SOURCE: Uyhelji et al. 2018, Methods (PMC5941663):
  "Blood samples were collected with an intravenous catheter approximately
   every 4 h during time awake on days two, four, and six ... from 08:00 to
   20:00 h, corresponding to 12 timepoints across one Baseline, one
   Experimental, and one Recovery day."
  => The 12 timepoints (t01..t12) are NOT a 24 h circadian course. They are
     4 daytime clock times (08:00, 12:00, 16:00, 20:00) repeated across 3
     phase-days. The series_matrix confirms the partition exactly:
        baseline    = t01,t02,t03,t04
        experimental= t05,t06,t07,t08
        recovery    = t09,t10,t11,t12
  We use ONLY the BASELINE phase (well-rested, before any sleep deprivation)
  as the clean course, giving 4 real clock times spanning the 12 h waking
  window 08:00-20:00. There is NO nighttime sampling in this study, so the
  course is daytime-only (not a full 24 h sweep) -- this is stated honestly in
  the viz subtitle/label.
        t01 -> 08:00 (hour 8)
        t02 -> 12:00 (hour 12)
        t03 -> 16:00 (hour 16)
        t04 -> 20:00 (hour 20)

Method per pathway module (mirrors analysis/circadian_pathway_timeseries.py):
  probe log2 expression -> map probe->gene symbol via GPL6244 annotation,
  average probes per gene -> z-score each gene across the SELECTED (baseline)
  samples -> pathway score(sample) = mean z over the module's genes present.
  Aggregate by timepoint (mean across subjects) and per subject.
  Peak hour = clock hour of the max mean score (within 08:00-20:00).

Inputs (download once from GEO; not committed):
  GSE98582_series_matrix.txt.gz   (matrix/)  -> log2 expr + sample metadata
  GPL6244.annot.gz                (platforms/)-> probe ID -> Gene symbol
Usage:
  python analysis/circadian_gse98582_timeseries.py \
      <GSE98582_series_matrix.txt.gz> <GPL6244.annot.gz> [out.json]
"""
import sys, gzip, json

# Same module gene sets as circadian_pathway_timeseries.py for comparability.
PATHS = {
 'oxphos': ['SDHA','SDHB','SDHC','UQCRC1','UQCRC2','UQCRFS1','ATP5F1A','ATP5F1B',
            'ATP5MC1','NDUFA1','NDUFB1','NDUFS1','NDUFV1','COX5A','COX6B1','COX4I1','CYC1'],
 'ifna':   ['IFIT1','IFIT3','MX1','MX2','ISG15','OAS1','OAS2','OAS3','RSAD2','IFI44',
            'IFI44L','STAT1','IRF7','OASL','USP18','HERC5'],
 'circ':   ['ARNTL','CLOCK','PER1','PER2','PER3','CRY1','CRY2','NR1D1','NR1D2','DBP',
            'TEF','NPAS2','CIART','BHLHE40','BHLHE41'],
 'hsp':    ['HSP90AA1','HSPA1A','HSPA1B','DNAJB1','HSPB1','HSPH1','BAG3','HSPA6',
            'DNAJA1','SERPINH1'],
 'neut':   ['ELANE','MPO','CEACAM8','CXCR2','S100A8','S100A9','FUT4','DEFA4','LCN2',
            'LTF','CAMP','CEACAM6'],
}

# Baseline timepoint -> clock hour (see header; from Uyhelji et al. 2018 Methods).
TP_HOUR = {'t01': 8, 't02': 12, 't03': 16, 't04': 20}
TPS = [8, 12, 16, 20]


def parse_char_row(cells, key):
    """cells = tab-split sample-characteristics line; return per-sample value for key."""
    vals = [c.strip().strip('"') for c in cells[1:]]
    if vals and vals[0].startswith(key + ':'):
        return [v.split(':', 1)[1].strip() for v in vals]
    return None


def main():
    matrix_path = sys.argv[1]
    annot_path = sys.argv[2]
    out_path = sys.argv[3] if len(sys.argv) > 3 else 'gse98582_real.json'

    # ---- 1. sample metadata (subject id, study phase, timepoint) ----------
    sid = phase = tp = None
    gsm_header = None
    with gzip.open(matrix_path, 'rt') as f:
        for line in f:
            if line.startswith('!Sample_characteristics_ch1'):
                cells = line.rstrip('\n').split('\t')
                for key, setter in (('subject id', 'sid'), ('study phase', 'phase'),
                                    ('timepoint', 'tp')):
                    got = parse_char_row(cells, key)
                    if got is not None:
                        if key == 'subject id': sid = got
                        elif key == 'study phase': phase = got
                        else: tp = got
            elif line.startswith('!series_matrix_table_begin'):
                gsm_header = next(f).rstrip('\n').split('\t')[1:]
                gsm_header = [g.strip().strip('"') for g in gsm_header]
                break
    nS = len(gsm_header)
    assert len(sid) == len(phase) == len(tp) == nS, (len(sid), len(phase), len(tp), nS)

    # Select BASELINE samples only (well-rested circadian course, t01-t04).
    sel = [i for i in range(nS) if phase[i] == 'baseline' and tp[i] in TP_HOUR]
    sel_subjects = sorted(set(sid[i] for i in sel))
    sel_hour = {i: TP_HOUR[tp[i]] for i in sel}

    # ---- 2. probe -> gene symbol (GPL6244 annot, 'Gene symbol' col, '///' multi) --
    probe2sym = {}
    wanted = set(g for L in PATHS.values() for g in L)
    with gzip.open(annot_path, 'rt') as f:
        for line in f:
            if line.startswith('#') or line.startswith('!') or line.startswith('^'):
                continue
            if line.startswith('ID\t'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 3:
                continue
            pid, sym = p[0], p[2]
            if not sym:
                continue
            first = sym.split('///')[0].strip()  # take primary symbol
            if first in wanted:
                probe2sym[pid] = first

    # ---- 3. read expression for probes that hit a wanted gene -------------
    # gene_vals[symbol] = list over selected samples of averaged-probe log2
    gene_probe_rows = {}  # symbol -> list of per-selected-sample probe values
    with gzip.open(matrix_path, 'rt') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                next(f)  # header
                break
        for line in f:
            if line.startswith('!series_matrix_table_end'):
                break
            p = line.rstrip('\n').split('\t')
            pid = p[0].strip().strip('"')
            sym = probe2sym.get(pid)
            if sym is None:
                continue
            vals = [float(p[1 + i]) for i in sel]  # selected samples only
            gene_probe_rows.setdefault(sym, []).append(vals)

    nsel = len(sel)
    # average probes per gene -> gene-level log2 expression across selected samples
    gene_expr = {}
    for sym, rows in gene_probe_rows.items():
        gene_expr[sym] = [sum(r[i] for r in rows) / len(rows) for i in range(nsel)]

    # ---- 4. z-score each gene across selected samples; module score = mean z ----
    def z(x):
        m = sum(x) / len(x)
        sd = (sum((a - m) ** 2 for a in x) / len(x)) ** 0.5 or 1.0
        return [(a - m) / sd for a in x]
    zg = {g: z(v) for g, v in gene_expr.items()}

    psample = {}
    genes_used = {}
    for pid, glist in PATHS.items():
        found = [g for g in glist if g in zg]
        genes_used[pid] = found
        psample[pid] = [sum(zg[g][k] for g in found) / len(found) for k in range(nsel)]

    # ---- 5. aggregate by timepoint (mean across subjects) and per subject -----
    sel_idx_pos = {orig: k for k, orig in enumerate(sel)}  # original col -> position in psample

    def scores_for(pid, subject=None):
        out = []
        for hour in TPS:
            ks = [sel_idx_pos[i] for i in sel
                  if sel_hour[i] == hour and (subject is None or sid[i] == subject)]
            out.append(round(sum(psample[pid][k] for k in ks) / len(ks), 4) if ks else 0.0)
        return out

    donors = [{'id': f'Subject {s}', 'scores': {pid: scores_for(pid, s) for pid in PATHS}}
              for s in sel_subjects]
    meanScores = {pid: scores_for(pid) for pid in PATHS}
    peak = {pid: TPS[max(range(len(TPS)), key=lambda k: meanScores[pid][k])] for pid in PATHS}

    out = {
        'title': 'GSE98582',
        'subtitle': ('Whole blood microarray · Uyhelji et al. 2018 · %d subjects · '
                     '4 daytime timepoints 08:00–20:00 · real') % len(sel_subjects),
        'nDonors': len(sel_subjects),
        'timepoints': TPS,
        'donors': donors,
        'meanScores': meanScores,
        'peak': peak,
        'genesUsed': genes_used,
    }
    json.dump(out, open(out_path, 'w'))
    print('wrote', out_path)
    print('subjects:', len(sel_subjects), '| selected samples:', nsel)
    print('genes per module:', {k: len(v) for k, v in genes_used.items()})
    print('peak hours:', peak)


if __name__ == '__main__':
    main()
