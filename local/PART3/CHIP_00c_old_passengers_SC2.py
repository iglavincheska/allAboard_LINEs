#!/usr/bin/env python3
"""PART3 step 0c — the old passenger copies of the IPO323 WT parent placed on the WT 18C R3 SC2 assembly.

Replaces the legacy FINAL/PART3/08.INSeffect_table5_copies_per_copy.tsv (old 08.INSeffect.py) read by CHIP_03.
Copies   every passenger copy (fam_148 / 164 / 1222) of the RNA_02 copy table (WT parent Earl Grey copies; copy id =
         WT parent copy id, as in MAP_01 and lib_groups).
Lift     both ends lifted with lib_liftover (WT parent -> SC2 PAF from CHIP_00a; + strand, MAPQ >= 20, longest
         alignment). Kept if both ends land on the same SC2 chromosome, in order, and the lifted length is within
         LEN_TOL of the parent length (a copy split by a rearrangement or lost from SC2 is left out and counted).
Groups   not assigned here: CHIP_03 takes the subgroup from lib_groups (RNA_02) via the copy id.
Output   local/out/CHIP/IPO323_SC2_old_passengers.tsv  copy_id, group, family, chrom, start, end (SC2, 0-based
         half-open), wt_chrom, wt_start, wt_end (1-based, as RNA_02), len_ratio
Run (after RNA_02 and CHIP_00a): python CHIP_00c_old_passengers_SC2.py
"""
import os
import numpy as np
import pandas as pd
import lib_liftover

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
RNA_COPIES = os.path.join(LOCAL_OUT, "RNA", "IPO323_TE_copies_expression.tsv")
PAF = os.path.join(OUT, "IPO323_WT_parent_to_SC2.paf")
LEN_TOL = 0.2            # lifted length within +- 20 % of the parent copy length


def main():
    t = pd.read_csv(RNA_COPIES, sep="\t", dtype={"family": str})
    t = t[t.group == "passenger"].copy()
    lift = lib_liftover.Lift(PAF)
    rows, why = [], {"no alignment": 0, "ends on different chromosomes / out of order": 0, "length changed": 0}
    for r in t.itertuples():
        c1, a = lift.point(r.Chr, int(r.Start) - 1)          # 0-based first base
        c2, b = lift.point(r.Chr, int(r.End) - 1)            # 0-based last base
        if c1 is None or c2 is None:
            why["no alignment"] += 1
            continue
        if c1 != c2 or b < a:
            why["ends on different chromosomes / out of order"] += 1
            continue
        L, Ls = int(r.End) - int(r.Start) + 1, b - a + 1
        if abs(Ls / L - 1) > LEN_TOL:
            why["length changed"] += 1
            continue
        rows.append({"copy_id": r.copy, "group": "old passenger", "family": r.family, "chrom": c1, "start": a,
                     "end": b + 1, "wt_chrom": r.Chr, "wt_start": int(r.Start), "wt_end": int(r.End),
                     "len_ratio": Ls / L})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "IPO323_SC2_old_passengers.tsv"), sep="\t", index=False, float_format="%.4g")
    print(f"passenger copies {len(t)}: placed on SC2 {len(out)}; left out: " +
          ", ".join(f"{k} {v}" for k, v in why.items()))


if __name__ == "__main__":
    main()
