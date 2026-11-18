#!/usr/bin/env python3
"""PART3 step 0d — the WT-parent copies used by the PART3 scripts, lifted ONCE onto the other three assemblies.

Copies   every passenger copy of the WT parent (RNA_02 table) and the matched other TEs (CHIP_00c).
Targets  WT 18C R3 SC2, +dim2 parent, +dim2 18C R2 SC1 (own assemblies), with the WT parent -> target PAFs (CHIP_00a).
Rule     lib_chip.lift_interval: both ends lifted (lib_liftover: + strand, MAPQ >= 20, longest alignment), same target
         contig, in order, lifted length within LIFT_LEN_RATIO of the parent length; otherwise not lifted.
Output   local/out/CHIP/IPO323_lifted_copies.tsv  copy_id, kind (passenger / matched other TE), family, assembly,
         chrom, start, end (1-based on the target), wt_chrom, wt_start, wt_end, len_ratio; one row per copy and
         target where the lift worked. Read by CHIP_03 (SC2: old passengers and matched TEs -> SC2 Earl Grey copies)
         and CHIP_06 (+dim2 own assemblies); replaces the former CHIP_00c_old_passengers_SC2.py.
Run (after RNA_02, CHIP_00a, CHIP_00c):  python CHIP_00d_lift_copies.py
"""
import os
import pandas as pd
import lib_chip as C
import lib_liftover

RNA_COPIES = os.path.join(C.LOCAL_OUT, "RNA", "IPO323_TE_copies_expression.tsv")
MATCHED = os.path.join(C.OUT, "IPO323_matched_otherTEs.tsv")


def main():
    t = pd.read_csv(RNA_COPIES, sep="\t", dtype={"family": str})
    p = t[t.group == "passenger"].rename(columns={"copy": "copy_id", "Chr": "chrom", "Start": "start", "End": "end"})
    p = p.assign(kind="passenger")[["copy_id", "kind", "family", "chrom", "start", "end"]]
    m = pd.read_csv(MATCHED, sep="\t").rename(columns={"copy": "copy_id"})
    m = m.assign(kind="matched other TE", family=m.copy_id.str.extract(r"FAMILY_(\d+)")[0])
    m = m[["copy_id", "kind", "family", "chrom", "start", "end"]]
    src = pd.concat([p, m], ignore_index=True)
    rows = []
    empty = [p_ for p_ in C.PAFS.values() if not os.path.exists(p_) or os.path.getsize(p_) == 0]
    if empty:
        raise SystemExit(f"missing or empty PAF(s): {empty} (run CHIP_00a) - stopped, nothing written")
    for asm, paf in C.PAFS.items():
        lf = lib_liftover.Lift(paf)
        n = {"passenger": 0, "matched other TE": 0}
        for r in src.itertuples():
            x = C.lift_interval(lf, r.chrom, r.start, r.end)
            if x is None:
                continue
            n[r.kind] += 1
            rows.append({"copy_id": r.copy_id, "kind": r.kind, "family": r.family, "assembly": asm, "chrom": x[0],
                         "start": x[1], "end": x[2], "wt_chrom": r.chrom, "wt_start": int(r.start),
                         "wt_end": int(r.end), "len_ratio": (x[2] - x[1] + 1) / (int(r.end) - int(r.start) + 1)})
        print(f"{asm}: lifted " + ", ".join(f"{k} {v} / {int((src.kind == k).sum())}" for k, v in n.items()))
    pd.DataFrame(rows).to_csv(os.path.join(C.OUT, "IPO323_lifted_copies.tsv"), sep="\t", index=False,
                              float_format="%.4g")


if __name__ == "__main__":
    main()
