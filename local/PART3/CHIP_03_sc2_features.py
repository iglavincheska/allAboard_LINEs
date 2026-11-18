#!/usr/bin/env python3
"""SC2 feature table: TE copies and genes of the WT 18C R3 SC2 assembly (own assembly, carries the new insertions)
with their groups and mappability. Read by CHIP_04 (new-insertion copies on SC2) and CHIP_06 (WT SC2 copy set).

Features   MAP_01 table of IPO323_WT_18C_R3_SC2 (Earl Grey TE copies + lifted genes; k-mer mappability).
Groups     each table row below is given to the SC2 Earl Grey copy with the largest overlap (>= MIN_OVL of the row):
  new insertion   the inserted sequence of each WT R3 SC2 call in the SC2 assembly (lib_sc2_insertions)
  old passengers  the WT-parent passenger copies lifted onto SC2 (CHIP_00d), subgroup from lib_groups (RNA_02;
                  expressed without a Δ5mC -> left out); table_copy = the WT-parent copy id
  matched TEs     the matched other TEs (CHIP_00c) lifted onto SC2 (CHIP_00d): group "other TEs",
                  matched_other_TE = True, table_copy = the WT-parent copy id -> the same control as in every line
  other TEs, genes  everything else (pilot fam_1058 and unplaced passenger-family copies left out)
copy_id    = table_copy where the copy came from the WT parent (pairing with the parent lines), else the SC2 copy id.
Mappability k-mer (MAP_01) and read-based (lib_chip.read_mappability: % uniquely mapped read pairs of SC2 ChIP + input,
           Euler CHIP_00b, 2own).
Output     local/out/CHIP/IPO323_SC2_mappability_per_feature.tsv
Run (after MAP_01 IPO323_WT_18C_R3_SC2, RNA_02, CHIP_00a-00d):  python CHIP_03_sc2_features.py
"""
import os
import numpy as np
import pandas as pd
import lib_chip as C
import lib_groups
import lib_sc2_insertions

KMER_TAB = os.path.join(C.OUT, f"kmer_mappability_{C.WT_E}_k150.tsv")
LIFTED = os.path.join(C.OUT, "IPO323_lifted_copies.tsv")                     # CHIP_00d
MIN_OVL = 0.5            # fraction of the table row covered by the chosen Earl Grey copy
NEW = "new insertion"


def match(feat, tab):
    """index of the feature (same chrom) with the largest overlap with each table row (0-based start, end), if >=
    MIN_OVL of the row."""
    out = {}
    by = {c: d for c, d in feat.groupby("chrom")}
    for i, r in tab.iterrows():
        d = by.get(r.chrom)
        if d is None:
            continue
        ov = np.minimum(d.end.to_numpy(), r.end) - np.maximum(d.start.to_numpy() - 1, r.start)   # feat 1-based
        if len(ov) and ov.max() >= MIN_OVL * (r.end - r.start):
            out[i] = d.index[int(np.argmax(ov))]
    return out


def main():
    f = pd.read_csv(KMER_TAB, sep="\t")
    f["group2"] = np.where(f.group == "gene", "gene", np.where(f.group == "other TEs", "other TEs", None))
    f["matched_other_TE"] = False
    f["table_copy"] = None
    te = f[f.type == "TE"]
    ins = lib_sc2_insertions.sc2_insertions()
    ins = ins[ins.in_SC2_assembly]
    new = pd.DataFrame({"chrom": ins.sc2_chrom.to_numpy(), "start": ins.sc2_start.astype(int).to_numpy(),
                        "end": ins.sc2_end.astype(int).to_numpy(),
                        "copy_id": [f"{c}:{p}" for c, p in zip(ins.chrom, ins.pos)]})
    lf = pd.read_csv(LIFTED, sep="\t")
    lf = lf[lf.assembly == C.WT_E].assign(start=lambda d: d.start - 1)       # 1-based -> 0-based start
    tables = (("new insertions", new), ("old passengers", lf[lf.kind == "passenger"].reset_index(drop=True)),
              ("matched other TEs", lf[lf.kind == "matched other TE"].reset_index(drop=True)))
    for name, rows in tables:
        m = match(te, rows)
        for i, j in m.items():
            cid = rows.loc[i, "copy_id"]
            if name == "new insertions":
                f.loc[j, "group2"] = NEW
            elif name == "old passengers":
                f.loc[j, "group2"] = lib_groups.subgroup(cid)                  # None -> left out
            else:
                f.loc[j, ["group2", "matched_other_TE"]] = ["other TEs", True]
            f.loc[j, "table_copy"] = cid
        print(f"  {name}: {len(m)} / {len(rows)} placed on an SC2 Earl Grey copy")
    f["copy_id"] = np.where(f.table_copy.notna(), f.table_copy, f["copy"])
    rm = C.read_mappability(C.WT_E, "2own")
    f["read_pct_unique"] = f["copy"].map(rm) if rm is not None else np.nan
    if rm is None:
        print("  NOTE: SC2 read mappability (CHIP_00b, 2own) not found -> read_pct_unique empty")
    f = f[f.group2.notna()].rename(columns={"group": "group_map01", "group2": "group"})
    f.to_csv(os.path.join(C.OUT, "IPO323_SC2_mappability_per_feature.tsv"), sep="\t", index=False,
             float_format="%.4g")
    print("  groups: " + ", ".join(f"{k} {v}" for k, v in f.group.value_counts().items()) +
          f"; matched other TEs {int(f.matched_other_TE.sum())}")


if __name__ == "__main__":
    main()
