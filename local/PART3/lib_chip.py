"""ChIP-seq settings and helpers shared by the PART3 scripts: line / mapping -> bigwig paths, the unique-input mask,
the genome z of CHIP_01, liftover of copies, read-based mappability. One definition each.

Mappings  2wtParent = every line mapped on the IPO323 WT parent assembly; 2own = every line on its own assembly
          (the WT parent is the same in both; the pipeline keeps it in 2wtParent).
Mask      a bp counts if the input of the SAME read type (unique reads: unique input; all reads: all-read input,
          1x-normalised) has coverage >= MIN_INPUT_COV there, so the all-read signal also covers bp that only
          multimapping reads reach (near-identical copies such as the new insertions).
Genome z  (log2(ChIP / input) - genome mean) / genome SD of that line, mapping, mark and read type, over NORM_BIN bins
          that pass the mask of that read type (CHIP_01 -> IPO323_genome_norm.tsv)."""
import os
import numpy as np
import pandas as pd
import lib_match

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
CHIP = f"{WP2}/data/08_ChIPseq/FINAL"
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
READS = ["unique", "all"]
WT_P, WT_E = "IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"
D_P, D_E = "IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1"
LINES = [WT_P, WT_E, D_P, D_E]
PAIRS = {"WT": (WT_P, WT_E), "+dim2": (D_P, D_E)}
MIN_INPUT_COV = 0.25
NORM_BIN = 1000
LIFT_LEN_RATIO = (0.8, 1.25)        # lifted copy length / parent length kept
NORM_TAB = os.path.join(OUT, "IPO323_genome_norm.tsv")
PAFS = {WT_E: os.path.join(OUT, "IPO323_WT_parent_to_SC2.paf"),
        D_P: os.path.join(OUT, "IPO323_WT_parent_to_dim2_parent.paf"),
        D_E: os.path.join(OUT, "IPO323_WT_parent_to_dim2_SC1.paf")}
READ_MAP = {(WT_P, "2wtParent"): os.path.join(OUT, f"read_mappability_2wtParent_{WT_P}.tsv"),
            (D_P, "2wtParent"): os.path.join(OUT, f"read_mappability_2wtParent_{WT_P}.tsv"),
            (WT_E, "2own"): os.path.join(OUT, f"read_mappability_2own_{WT_E}.tsv")}
READ_MIN_PAIRS = 10                 # read mappability: copies with fewer read pairs -> NaN


def mapping_dir(line, mapping):
    m = "2wtParent" if line == WT_P else mapping
    return f"{CHIP}/{m}/4_bigwig"


def bw_path(line, mapping, mark, reads="unique"):
    return f"{mapping_dir(line, mapping)}/{line}_{mark}_mean.{reads}.log2ratio.bw"


def input_path(line, mapping, reads="unique"):
    """input track of that read type (the mask of that read type)."""
    return f"{mapping_dir(line, mapping)}/{line}_input.{reads}.1x.bw"


def peaks_path(line, mapping, mark, reads="unique"):
    m = "2wtParent" if line == WT_P else mapping
    return f"{CHIP}/{m}/6_peaksets{'' if reads == 'unique' else '_all'}/{mark}_{line}.consensus_min2.bed"


def compartment(chrom):
    """core / accessory (lib_match.ACCESSORY_FROM: the one definition)."""
    return lib_match.compartment(pd.Series(chrom).astype(str).reset_index(drop=True))


_NORM = {}


def norm(line, mapping, mark, reads="unique"):
    """(genome mean, genome SD) from CHIP_01."""
    if not _NORM:
        t = pd.read_csv(NORM_TAB, sep="\t")
        for r in t.itertuples():
            _NORM[(r.line, r.mapping, r.mark, r.read_type)] = (r.genome_mean, r.genome_sd)
    return _NORM[(line, "2wtParent" if line == WT_P else mapping, mark, reads)]


def lift_interval(lift, chrom, start, end):
    """1-based [start, end] on the WT parent -> (chrom, start, end) 1-based on the target, or None (ends on different
    contigs / out of order / length outside LIFT_LEN_RATIO / not aligned)."""
    c1, a = lift.point(chrom, int(start) - 1)
    c2, b = lift.point(chrom, int(end) - 1)
    if c1 is None or c1 != c2 or b < a:
        return None
    r = (b - a + 1) / (int(end) - int(start) + 1)
    if not LIFT_LEN_RATIO[0] <= r <= LIFT_LEN_RATIO[1]:
        return None
    return c1, int(a) + 1, int(b) + 1


def read_mappability(line, mapping):
    """copy id -> % uniquely mapped read pairs (ChIP + input of that line, Euler CHIP_00b); NaN below READ_MIN_PAIRS.
    Only for the line / mapping combinations the counts exist for (READ_MAP)."""
    p = READ_MAP.get((line, "2wtParent" if line == WT_P else mapping))
    if p is None or not os.path.exists(p):
        return None
    r = pd.read_csv(p, sep="\t")
    r = r[r["sample"].str.startswith(line + "_")]
    a = r.groupby("feature")[["pairs_all", "pairs_unique"]].sum()
    return pd.Series(np.where(a.pairs_all >= READ_MIN_PAIRS, 100 * a.pairs_unique / a.pairs_all.replace(0, np.nan),
                              np.nan), index=a.index)
