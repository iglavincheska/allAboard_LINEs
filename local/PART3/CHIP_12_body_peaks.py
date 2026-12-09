#!/usr/bin/env python3
"""Peak coverage of the TE bodies in the four IPO323 lines (Supp Fig 7b): how much of each copy lies in consensus peaks,
and is the copy marked?

Copies     CHIP_06 IPO323_lines_body_per_copy.tsv, each line on its own assembly (OWN mapping; coordinates already on that
           assembly): old passenger subgroups, new insertions (WT SC2 only), matched other TEs.
Peaks      consensus peaks (>= 2 / 3 replicates, MACS2) of that line, mark and read set on the same assembly
           (lib_chip.peaks_path): unique reads (6_peaksets) and all reads incl. multimappers (6_peaksets_all).
Per copy   pct_<mark>    = % of all body bp inside a peak
           pctmap_<mark> = % of the mappable body bp inside a peak; mappable = input of the same read set >=
                           MIN_INPUT_COV (lib_chip); NaN below MIN_MAPPABLE_BP mappable bp
           marked        = pctmap >= MARKED_PCT
Tests      within each line and mark, every pair of groups: coverage (pctmap) by van Elteren (core / accessory strata);
           % marked by Fisher's exact test; BH per table and read set -> compact letters.
NB peaks of unique reads are under-called at low-mappability copies (new insertions), so their unique-read coverage is a
   lower bound; the all-read set is the check.
Outputs    local/out/CHIP/IPO323_lines_body_peaks_per_copy{,_allreads}.tsv, IPO323_lines_body_peaks_groups{,_allreads}.tsv,
           IPO323_lines_body_peaks_pairwise{,_allreads}.tsv, IPO323_lines_body_marked{,_allreads}.tsv,
           IPO323_lines_body_marked_pairwise{,_allreads}.tsv
Run (after CHIP_06):  python CHIP_12_body_peaks.py   [unique|all]
"""
import os
import sys
from itertools import combinations
import numpy as np
import pandas as pd
import pyBigWig
from scipy import stats
import lib_chip as C
import lib_stats as S

BODY = os.path.join(C.OUT, "IPO323_lines_body_per_copy.tsv")
OWN = {C.WT_P: "2wtParent", C.WT_E: "2own", C.D_P: "2own", C.D_E: "2own"}
MIN_MAPPABLE_BP = 200
MARKED_PCT = 50
MATCHED = "other TEs"              # reference group of the change-vs-matched test
GROUPS = ["new insertion", "passenger: expressed, no 5mC gain", "passenger: expressed, 5mC gain",
          "passenger: not expressed", "other TEs"]


def load_peaks(f):
    pk = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    res = {}
    for ch, d in pk.groupby("chrom"):
        iv = d.sort_values("start")[["start", "end"]].to_numpy()
        merged = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        res[ch] = np.array(merged)
    return res


def coverage(c, peaks, inp):
    a_all, a_map, n_map = (np.full(len(c), np.nan) for _ in range(3))
    chroms = inp.chroms()
    for k, r in enumerate(c.itertuples()):
        if r.chrom not in chroms:
            continue
        s0, e0 = int(r.start) - 1, int(r.end)
        if e0 <= s0:
            continue
        inpk = np.zeros(e0 - s0, bool)
        P = peaks.get(r.chrom)
        if P is not None:
            for a, b in P[(P[:, 1] > s0) & (P[:, 0] < e0)]:
                inpk[max(a, s0) - s0:min(b, e0) - s0] = True
        mp = np.nan_to_num(np.array(inp.values(r.chrom, s0, e0), float)) >= C.MIN_INPUT_COV
        a_all[k], n_map[k] = 100 * inpk.mean(), mp.sum()
        if mp.sum() >= MIN_MAPPABLE_BP:
            a_map[k] = 100 * inpk[mp].mean()
    return a_all, a_map, n_map


def main(reads):
    suf = "" if reads == "unique" else "_allreads"
    b = pd.read_csv(BODY, sep="\t", low_memory=False)
    rows = []
    for ln, mp in OWN.items():
        c = b[(b.line == ln) & (b.mapping == mp)][["line", "copy", "copy_id", "group", "compartment", "chrom", "start",
                                                     "end"]].reset_index(drop=True)
        inp = pyBigWig.open(C.input_path(ln, mp, reads))
        for m in C.MARKS:
            f = C.peaks_path(ln, mp, m, reads)
            if not os.path.exists(f):
                print(f"  WARNING: {f} not found")
                c[f"pct_{m}"] = c[f"pctmap_{m}"] = np.nan
                continue
            c[f"pct_{m}"], c[f"pctmap_{m}"], c["mappable_bp"] = coverage(c, load_peaks(f), inp)
        rows.append(c)
    d = pd.concat(rows, ignore_index=True)
    d.to_csv(os.path.join(C.OUT, f"IPO323_lines_body_peaks_per_copy{suf}.tsv"), sep="\t", index=False,
             float_format="%.4g")
    g, pw, mk, mkp = [], [], [], []
    for ln, q in d.groupby("line"):
        for m in C.MARKS:
            cm = f"pctmap_{m}"
            for gr in GROUPS:
                for metric, cc in (("all_bp", f"pct_{m}"), ("mappable_bp", cm)):
                    v = q.loc[q.group == gr, cc].dropna()
                    if len(v):
                        g.append({"line": ln, "group": gr, "mark": m, "metric": metric, "n": len(v), "mean": v.mean(),
                                  "se": v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan,
                                  "median": v.median(), "frac_any": (v > 0).mean()})
                v = q.loc[q.group == gr, cm].dropna()
                if len(v):
                    k = int((v >= MARKED_PCT).sum())
                    lo, hi = stats.binomtest(k, len(v)).proportion_ci(0.95, method="wilson")
                    mk.append({"line": ln, "group": gr, "mark": m, "n": len(v), "n_marked": k,
                               "pct_marked": 100 * k / len(v), "ci_lo": 100 * lo, "ci_hi": 100 * hi})
            present = [x for x in GROUPS if q.loc[q.group == x, cm].notna().any()]
            for ga, gb in combinations(present, 2):
                A, B = q[(q.group == ga) & q[cm].notna()], q[(q.group == gb) & q[cm].notna()]
                pw.append({"line": ln, "mark": m, "group_a": ga, "group_b": gb, "n_a": len(A), "n_b": len(B),
                           "median_a": A[cm].median(), "median_b": B[cm].median(),
                           "P_stratified": S.van_elteren(A[cm], B[cm], A.compartment, B.compartment)})
                ka, kb = int((A[cm] >= MARKED_PCT).sum()), int((B[cm] >= MARKED_PCT).sum())
                mkp.append({"line": ln, "mark": m, "group_a": ga, "group_b": gb, "n_a": len(A), "n_b": len(B),
                            "pct_marked_a": 100 * ka / len(A), "pct_marked_b": 100 * kb / len(B),
                            "P_fisher": stats.fisher_exact([[ka, len(A) - ka], [kb, len(B) - kb]]).pvalue})
    # parent -> evolved change per copy, per genotype / mark / group: the paired test of the change and the
    # change against the matched other TEs, with the columns of IPO323_flank_peak_change.tsv so the body and the
    # flank panels report the same two tests (Supp Fig 7b / Supp Fig 8b)
    ch = []
    for gt, (par, ev) in C.PAIRS.items():
        P_, E_ = d[d.line == par], d[d.line == ev]
        for m in C.MARKS:
            for metric, cc in (("all_bp", f"pct_{m}"), ("mappable_bp", f"pctmap_{m}")):
                j = P_[["copy_id", "group", cc]].merge(E_[["copy_id", cc]], on="copy_id",
                                                       suffixes=("_par", "_ev")).dropna()
                if j.empty:
                    continue
                j = j.assign(delta=j[f"{cc}_ev"] - j[f"{cc}_par"])
                ref = j.loc[j.group == MATCHED, "delta"]
                for gr in GROUPS:
                    x = j[j.group == gr]
                    if len(x) < 3:
                        continue
                    row = {"genotype": gt, "mark": m, "group": gr, "metric": metric, "reads": reads, "n": len(x),
                           "parent_pct": x[f"{cc}_par"].mean(), "evolved_pct": x[f"{cc}_ev"].mean(),
                           "change_pct_points": x.delta.mean(),
                           "change_se": x.delta.std(ddof=1) / np.sqrt(len(x)),
                           "median_change": x.delta.median(),
                           "P_paired_wilcoxon": stats.wilcoxon(x[f"{cc}_ev"], x[f"{cc}_par"]).pvalue
                           if x.delta.abs().sum() > 0 else np.nan}
                    row["P_change_vs_matched_MWU"] = (stats.mannwhitneyu(x.delta, ref).pvalue
                                                      if gr != MATCHED and len(ref) else np.nan)
                    ch.append(row)
    CH = pd.DataFrame(ch)
    for c_ in ("P_paired_wilcoxon", "P_change_vs_matched_MWU"):      # BH within metric and mark, as reported
        CH[c_ + "_BH"] = CH.groupby(["metric", "mark"], dropna=False)[c_].transform(lambda s: S.bh(s))
    PW, MKP = pd.DataFrame(pw), pd.DataFrame(mkp)
    PW["P_stratified_BH"] = S.bh(PW.P_stratified)
    MKP["P_fisher_BH"] = S.bh(MKP.P_fisher)
    for t, name in ((pd.DataFrame(g), "peaks_groups"), (PW, "peaks_pairwise"), (pd.DataFrame(mk), "marked"),
                    (MKP, "marked_pairwise"), (CH, "peak_change")):
        t.to_csv(os.path.join(C.OUT, f"IPO323_lines_body_{name}{suf}.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"{reads}: " + pd.DataFrame(mk).pivot_table(index="group", columns=["mark", "line"], values="pct_marked")
          .round(0).to_string())


if __name__ == "__main__":
    for rd in (sys.argv[1:] or C.READS):
        main(rd)
