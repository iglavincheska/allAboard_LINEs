"""Shared inputs and helpers for the local 5mC pre-processing (parents, +dim2 vs -dim2).

Inputs come from the HPC PacBio pipeline v2 (pb-CpG-tools, 'combined' bigwigs, all samples of a strain
mapped to that strain's WT-parent assembly) and the WT-parent annotations.
WP2 root can be overridden with the environment variable WP2_ROOT (default: the Mac path).
"""
import os
import sys
import bisect
import numpy as np
import pyBigWig

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
BW_DIR = f"{WP2}/data/09_PacBio/FINAL/5mC"
ANNOT_DIR = f"{WP2}/data/01_annotations/new_parent_assemblies"
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")

STRAIN_ORDER = ["IPO323", "3D7", "IR0126B", "IR0148B"]
WT_DIM2_STATUS = {"IPO323": "-dim2", "3D7": "-dim2", "IR0126B": "+dim2", "IR0148B": "+dim2"}
EXCLUDE_CHROMS = {"mt"}           # mitochondrial contig is in the v2 bigwigs; not part of the nuclear analysis
MIN_CPG = 5                       # min CpG sites with data per feature, in each genotype

PARENT_BW = {   # genotype -> bigwig (09_PacBio/FINAL/5mC)
    "IPO323": {"WT": "1-IPO323-WT-PB.cpg.combined.bw", "+dim2": "2-IPO323+dim2-PB.cpg.combined.bw"},
    "3D7": {"WT": "5_3D7-WT_parent.cpg.combined.bw", "+dim2": "6_3D7+dim2_c13.cpg.combined.bw"},
    "IR0126B": {"WT": "3-IR0126B-WT-PB.cpg.combined.bw", "-dim2": "4-IR0126B-dim2-PB.cpg.combined.bw"},
    "IR0148B": {"WT": "9_IR0148B-WT_parent.cpg.combined.bw", "-dim2": "10_IR0148B-dim2_c219_parent.cpg.combined.bw"},
}
ANNOTATIONS = {
    "IPO323": {"te_bed": "IPO323_WT_parent.renamed.clean.fasta.filteredRepeats.bed",
               "te_gff": "IPO323_WT_parent.renamed.clean.filteredRepeats.gff",
               "cds_gff": "IPO323_WT_parent.renamed.clean.genesLifted.gff"},
    "3D7": {"te_bed": "3D7_WT_parent.renamed.clean.fasta.filteredRepeats.bed",
            "te_gff": "3D7_WT_parent.renamed.clean.filteredRepeats.gff",
            "cds_gff": "3D7_WT_parent.renamed.clean.genesLifted.gff"},
    "IR0126B": {"te_bed": "IR0126B_WT_parent.renamed.clean.filteredRepeats.bed",
                "te_gff": "IR0126B_WT_parent.renamed.clean.filteredRepeats.gff",
                "cds_gff": "IR0126B_WT_parent.renamed.clean.genesLifted.gff"},
    "IR0148B": {"te_bed": "IR0148B_WT_parent.renamed.clean.fasta.filteredRepeats.bed",
                "te_gff": "IR0148B_WT_parent.renamed.clean.filteredRepeats.gff",
                "cds_gff": "IR0148B_WT_parent.renamed.clean.genesLifted.gff"},
}


def annot(strain, kind):
    return os.path.join(ANNOT_DIR, ANNOTATIONS[strain][kind])


def status_files(strain):
    """{'-dim2': path, '+dim2': path}; WT is -dim2 in IPO323/3D7 and +dim2 in IR0126B/IR0148B."""
    out = {}
    for genotype, fname in PARENT_BW[strain].items():
        status = WT_DIM2_STATUS[strain] if genotype == "WT" else genotype
        out[status] = os.path.join(BW_DIR, fname)
    if set(out) != {"-dim2", "+dim2"}:
        sys.exit(f"ERROR: {strain} needs exactly one -dim2 and one +dim2 bigwig: {out}")
    return out


# ---------------------------------------------------------------- intervals
def parse_gff_cds(path):
    """chrom -> list of (start, end), 0-based half-open, feature type CDS."""
    iv = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[2].lower() == "cds":
                iv.setdefault(f[0], []).append((int(f[3]) - 1, int(f[4])))
    return iv


def merge_intervals(intervals):
    if not intervals:
        return []
    ivs = sorted(intervals)
    merged = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [tuple(i) for i in merged]


def subtract_from_interval(interval, subtract_ivs):
    pieces = [interval]
    for gs, ge in subtract_ivs:
        new = []
        for ps, pe in pieces:
            if ge <= ps or gs >= pe:
                new.append((ps, pe))
                continue
            if gs > ps:
                new.append((ps, gs))
            if ge < pe:
                new.append((ge, pe))
        pieces = new
    return [p for p in pieces if p[1] > p[0]]


def overlapping_intervals(query, sorted_intervals, sorted_starts):
    qs, qe = query
    i = bisect.bisect_left(sorted_starts, qe) - 1
    hits = []
    while i >= 0:
        s, e = sorted_intervals[i]
        if e <= qs:
            break
        hits.append((s, e))
        i -= 1
    return hits


def remove_cds(interval, cds_ivs, cds_starts):
    hits = overlapping_intervals(interval, cds_ivs, cds_starts)
    return subtract_from_interval(interval, hits) if hits else [interval]


# ---------------------------------------------------------------- bigwigs
def load_bw(path):
    """({chrom: (CpG starts, cumulative sum of values)}, {chrom: length}); excluded chroms dropped."""
    if not os.path.exists(path):
        sys.exit(f"ERROR: bigwig not found: {path}")
    bw = pyBigWig.open(path)
    lengths = {c: n for c, n in bw.chroms().items() if c not in EXCLUDE_CHROMS}
    arrays = {}
    for chrom in lengths:
        iv = bw.intervals(chrom)
        if not iv:
            arrays[chrom] = (np.zeros(0, dtype=np.int64), np.zeros(1))
            continue
        a = np.asarray(iv, dtype=float)
        ok = ~np.isnan(a[:, 2])
        arrays[chrom] = (a[ok, 0].astype(np.int64), np.concatenate([[0.0], np.cumsum(a[ok, 2])]))
    bw.close()
    return arrays, lengths


def load_pair(strain):
    files = status_files(strain)
    arr_m, len_m = load_bw(files["-dim2"])
    arr_p, len_p = load_bw(files["+dim2"])
    if len_m != len_p:
        sys.exit(f"ERROR {strain}: -dim2 and +dim2 bigwigs are not on the same reference")
    return arr_m, arr_p, len_m


def piece_groups(pieces_per_feature, chroms):
    """chrom -> (piece starts, piece ends, feature index)."""
    tmp = {}
    for i, (chrom, pieces) in enumerate(zip(chroms, pieces_per_feature)):
        for s, e in pieces:
            tmp.setdefault(chrom, []).append((s, e, i))
    return {c: tuple(np.array(col, dtype=np.int64) for col in zip(*v)) for c, v in tmp.items()}


def feature_means(arrays, groups, n_feat):
    """Mean CpG methylation per feature (NaN if < MIN_CPG CpG sites with data) and CpG count."""
    sums = np.zeros(n_feat)
    counts = np.zeros(n_feat, dtype=np.int64)
    for chrom, (ps, pe, idx) in groups.items():
        if chrom not in arrays:
            continue
        starts, cum = arrays[chrom]
        lo = np.searchsorted(starts, ps, side="left")
        hi = np.searchsorted(starts, pe, side="left")
        np.add.at(sums, idx, cum[hi] - cum[lo])
        np.add.at(counts, idx, hi - lo)
    with np.errstate(invalid="ignore", divide="ignore"):
        means = np.where(counts >= MIN_CPG, sums / counts, np.nan)
    return means, counts
