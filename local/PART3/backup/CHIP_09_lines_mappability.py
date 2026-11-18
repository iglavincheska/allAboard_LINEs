"""Read-based (unique-read) mappability of the TE groups in each of the four IPO323 lines (Supp Fig 10a).

Per copy and line: % of the read pairs on the copy that are uniquely mapped (MAPQ >= 30), pooled over all ChIP
libraries (3 marks x 3 replicates) and the input of that line, from the Euler counts (CHIP_read_mappability.slurm):
  WT parent, +dim2 parent, +dim2 18C R2 SC1  on the WT parent assembly (2wtParent; read_mappability_2wtParent_IPO323_WT_parent*.tsv)
  WT 18C R3 SC2                              on its own assembly (2own; read_mappability_2own_IPO323_WT_18C_R3_SC2.tsv;
                                             carries the new insertions)
Copies and groups = those of CHIP_06 (IPO323_lines_body_per_copy.tsv): new insertions (SC2 only), passengers split by
RNA_03 (not expressed / expressed, 5mC gain / expressed, no gain), matched other TEs (lib_match, per assembly).
Copies with fewer than MIN_PAIRS read pairs in a line are left out for that line.
Outputs  local/out/CHIP/IPO323_lines_mappability_per_copy.tsv   copy, group, line, pairs_all, pairs_unique, pct_unique
         local/out/CHIP/IPO323_lines_mappability_groups.tsv     line, group, n, median, q25, q75, mean
Run (after CHIP_06):  python CHIP_09_lines_mappability.py
"""
import os
import glob
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
BODY = os.path.join(OUT, "IPO323_lines_body_per_copy.tsv")
COUNTS = {"2wtParent": sorted(glob.glob(os.path.join(OUT, "read_mappability_2wtParent_IPO323_WT_parent*.tsv"))),
          "2own": [os.path.join(OUT, "read_mappability_2own_IPO323_WT_18C_R3_SC2.tsv")]}
LINE_MODE = {"IPO323_WT_parent": "2wtParent", "IPO323_dim2_parent": "2wtParent",
             "IPO323_dim2_18C_R2_SC1": "2wtParent", "IPO323_WT_18C_R3_SC2": "2own"}
MIN_PAIRS = 10


def main():
    b = pd.read_csv(BODY, sep="\t")[["copy", "group", "line"]].drop_duplicates()
    cnt = {}
    for mode, files in COUNTS.items():
        parts = [pd.read_csv(f, sep="\t") for f in files if os.path.exists(f)]
        cnt[mode] = pd.concat(parts, ignore_index=True).drop_duplicates() if parts else pd.DataFrame()
        print(f"{mode}: {len(parts)} file(s), samples: "
              f"{sorted(set(cnt[mode]['sample'].str.replace(r'_(H3K\w+_R\d|input)$', '', regex=True))) if parts else '-'}")
    rows = []
    for ln, mode in LINE_MODE.items():
        c = cnt[mode]
        if not len(c):
            continue
        c = c[c["sample"].str.startswith(ln + "_")]
        if not len(c):
            print(f"  WARNING: no counts for {ln} (run CHIP_read_mappability.slurm for it)")
            continue
        agg = c.groupby("feature")[["pairs_all", "pairs_unique"]].sum()
        x = b[b.line == ln].join(agg, on="copy")
        x["pct_unique"] = np.where(x.pairs_all >= MIN_PAIRS, 100 * x.pairs_unique / x.pairs_all, np.nan)
        rows.append(x)
        print(f"  {ln}: {x.pct_unique.notna().sum()} / {len(x)} copies with >= {MIN_PAIRS} pairs")
    d = pd.concat(rows, ignore_index=True)
    d.to_csv(os.path.join(OUT, "IPO323_lines_mappability_per_copy.tsv"), sep="\t", index=False, float_format="%.4g")
    g = d.dropna(subset=["pct_unique"]).groupby(["line", "group"]).pct_unique
    s = pd.DataFrame({"n": g.size(), "median": g.median(), "q25": g.quantile(0.25), "q75": g.quantile(0.75),
                      "mean": g.mean()}).reset_index()
    s.to_csv(os.path.join(OUT, "IPO323_lines_mappability_groups.tsv"), sep="\t", index=False, float_format="%.4g")
    print(s.round(1).to_string(index=False))


if __name__ == "__main__":
    main()
