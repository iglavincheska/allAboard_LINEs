"""Significance tests for the body chromatin of the TE groups in the four IPO323 lines (Supp Fig 10b).

Input: CHIP_06 IPO323_lines_body_per_copy.tsv (genome z per copy, unique reads; new insertions only in WT R3 SC2 on its
own assembly; matched other TEs per assembly; copy_id = the parent-assembly copy for the old passengers in SC2).
Question 1 - do the groups differ within a line (in WT R3 SC2: do the new insertions differ from the other
  passengers)? Per line and mark, all pairs of groups: Mann-Whitney U and van Elteren (Wilcoxon stratified by core /
  accessory compartment); BH within line x mark.  -> compact letters per line (Supp Fig 10b).
Question 2 - do WT and +dim2 differ for the same copies? Per group and mark, WT parent vs +dim2 parent and
  WT R3 SC2 vs +dim2 R2 SC1 on the same copies (paired by copy_id; old passengers and matched TEs of the WT parent
  assembly), paired Wilcoxon, median paired difference (WT - +dim2); BH over all rows. NB the matched-TE set of SC2 is
  drawn on the SC2 assembly, so for "other TEs" only the copies present in both are paired.
Outputs  local/out/CHIP/IPO323_lines_body_pairwise.tsv   mark, line, group_a, group_b, n_a, n_b, median_a/b,
                                                          P_pairwise_MWU(_BH), P_stratified(_BH)
         local/out/CHIP/IPO323_lines_body_WTvsdim2.tsv   stage, mark, group, n_pairs, median_diff_WT_minus_dim2,
                                                          P_paired_wilcoxon(_BH)
Run (after CHIP_06):  python CHIP_10_body_tests.py
"""
import os
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import stats
from CHIP_02_parent_chromatin import bh, van_elteren

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
BODY = os.path.join(OUT, "IPO323_lines_body_per_copy.tsv")
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
GROUPS = ["new insertion", "passenger: expressed, no 5mC gain", "passenger: expressed, 5mC gain",
          "passenger: not expressed", "other TEs"]
STAGES = {"parent": ("IPO323_WT_parent", "IPO323_dim2_parent"),
          "evolved": ("IPO323_WT_18C_R3_SC2", "IPO323_dim2_18C_R2_SC1")}


def main():
    d = pd.read_csv(BODY, sep="\t")
    # ---- question 1: between groups, within each line ---------------------------------------------------------
    rows = []
    for ln, q in d.groupby("line"):
        for m in MARKS:
            gs = [g for g in GROUPS if q.loc[q.group == g, m].notna().any()]
            part = []
            for ga, gb in combinations(gs, 2):
                A, B = q[(q.group == ga) & q[m].notna()], q[(q.group == gb) & q[m].notna()]
                part.append({"mark": m, "line": ln, "group_a": ga, "group_b": gb, "n_a": len(A), "n_b": len(B),
                             "median_a": A[m].median(), "median_b": B[m].median(),
                             "P_pairwise_MWU": stats.mannwhitneyu(A[m], B[m]).pvalue,
                             "P_stratified": van_elteren(A[m].to_numpy(), B[m].to_numpy(),
                                                         A.compartment.to_numpy(), B.compartment.to_numpy())})
            if part:
                p = pd.DataFrame(part)
                for c in ("P_pairwise_MWU", "P_stratified"):
                    k = p[c].notna()
                    p.loc[k, c + "_BH"] = bh(p.loc[k, c].to_numpy())
                rows.append(p)
    P = pd.concat(rows, ignore_index=True)
    P.to_csv(os.path.join(OUT, "IPO323_lines_body_pairwise.tsv"), sep="\t", index=False, float_format="%.5g")
    print(P[(P.line == "IPO323_WT_18C_R3_SC2") & (P.group_a == "new insertion")]
          [["mark", "group_b", "median_a", "median_b", "P_stratified_BH"]].round(4).to_string(index=False))

    # ---- question 2: WT vs +dim2 on the same copies -----------------------------------------------------------
    rr = []
    for stage, (wt, dm) in STAGES.items():
        a = d[d.line == wt].set_index("copy_id")
        b = d[d.line == dm].set_index("copy_id")
        for g in GROUPS:
            ia = a.index[a.group == g].intersection(b.index[b.group == g])
            for m in MARKS:
                x, y = a.loc[ia, m], b.loc[ia, m]
                ok = x.notna().to_numpy() & y.notna().to_numpy()
                x, y = x.to_numpy()[ok], y.to_numpy()[ok]
                if len(x) < 5:
                    continue
                rr.append({"stage": stage, "mark": m, "group": g, "WT_line": wt, "dim2_line": dm, "n_pairs": len(x),
                           "median_WT": np.median(x), "median_dim2": np.median(y),
                           "median_diff_WT_minus_dim2": np.median(x - y),
                           "P_paired_wilcoxon": stats.wilcoxon(x, y).pvalue if np.any(x != y) else np.nan})
    W = pd.DataFrame(rr)
    k = W.P_paired_wilcoxon.notna()
    W.loc[k, "P_paired_wilcoxon_BH"] = bh(W.loc[k, "P_paired_wilcoxon"].to_numpy())
    W.to_csv(os.path.join(OUT, "IPO323_lines_body_WTvsdim2.tsv"), sep="\t", index=False, float_format="%.5g")
    print(W[["stage", "mark", "group", "n_pairs", "median_diff_WT_minus_dim2", "P_paired_wilcoxon_BH"]]
          .round(4).to_string(index=False))


if __name__ == "__main__":
    main()
