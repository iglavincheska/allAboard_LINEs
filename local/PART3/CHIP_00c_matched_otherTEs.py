#!/usr/bin/env python3
"""PART3 step 0c — the matched other-TE control, drawn ONCE for every PART3 script (CHIP_02, CHIP_03, CHIP_04, CHIP_06).

Cases    every old passenger copy of the WT parent with a subgroup (lib_groups / RNA_02: not expressed, expressed +
         5mC gain, expressed no gain) and every new insertion of WT 18C R3 SC2 found in the SC2 assembly
         (lib_sc2_insertions), all on the WT parent assembly: copies with their coordinates; new insertions at their
         parent insertion site, with the inserted length (paf_len).
Pool     the other TE copies of the WT parent (MAP_01 table, group "other TEs").
Rule     lib_match: one pool copy per case, without replacement, same core / accessory compartment, similar length,
         similar TE content of the 0.25-2.5 kb flanks; tolerances widened step by step; cases sorted by id and taken in
         a seeded random order (MATCH_SEED) -> reproducible.
Use      one pooled control = all partners (old passengers + new insertions); every partner keeps the id and group of
         the case it was matched to (matched_to, matched_to_group), so a per-group control stays available.
Output   local/out/CHIP/IPO323_matched_otherTEs.tsv  copy, chrom, start, end (1-based, WT parent), length, compartment,
         flank_te, matched_to, matched_to_group
Run (after MAP_01, RNA_02, CHIP_00a; lib_sc2_insertions needs TE_01):  python CHIP_00c_matched_otherTEs.py
"""
import os
import numpy as np
import pandas as pd
import lib_chip as C
import lib_groups
import lib_match
import lib_sc2_insertions

PARENT_FEAT = os.path.join(C.OUT, f"kmer_mappability_{C.WT_P}_k150.tsv")       # MAP_01
NEW = "new insertion"


def main():
    f = pd.read_csv(PARENT_FEAT, sep="\t")
    te = f[f.type == "TE"].reset_index(drop=True)
    te["compartment"] = C.compartment(te.chrom)
    te["flank_te"] = lib_match.flank_te_fraction(te, te)
    # cases: old passengers with a subgroup
    p = te[te.group == "passenger"].copy()
    p["case_group"] = lib_groups.subgroup_of(p["copy"]).to_numpy()
    p = p[p.case_group.notna()]
    old = p.assign(case=p["copy"])[["case", "case_group", "chrom", "start", "end", "length", "compartment",
                                    "flank_te"]]
    # cases: new insertions (parent site, inserted length)
    ins = lib_sc2_insertions.sc2_insertions()
    ins = ins[ins.in_SC2_assembly].copy()
    if ins.empty:                                  # an empty / missing SC2 PAF gives no new insertions
        raise SystemExit(f"no new insertion found in the SC2 assembly: check {C.PAFS[C.WT_E]} (CHIP_00a) - stopped, "
                         "nothing written")
    site = pd.DataFrame({"chrom": ins.chrom.to_numpy(), "start": ins.pos.astype(int).to_numpy() + 1,
                         "end": ins.pos.astype(int).to_numpy()})
    new = pd.DataFrame({"case": [f"{c}:{q}" for c, q in zip(ins.chrom, ins.pos)], "case_group": NEW,
                        "chrom": site.chrom, "start": site.start, "end": site.end,
                        "length": ins.paf_len.astype(int).to_numpy(), "compartment": C.compartment(site.chrom),
                        "flank_te": lib_match.flank_te_fraction(site, te)})
    cases = pd.concat([old, new], ignore_index=True).drop_duplicates("case").sort_values("case").set_index("case")
    pool = te[te.group == "other TEs"].sort_values("copy").set_index("copy")
    print(f"cases: " + ", ".join(f"{g} {n}" for g, n in cases.case_group.value_counts().items()))
    pairs = lib_match.match_pairs(cases, pool)
    out = pool.loc[list(pairs.values()), ["chrom", "start", "end", "length", "compartment", "flank_te"]].copy()
    out["matched_to"] = list(pairs.keys())
    out["matched_to_group"] = cases.loc[list(pairs.keys()), "case_group"].to_numpy()
    out = out.reset_index().sort_values(["matched_to_group", "copy"])
    out.to_csv(os.path.join(C.OUT, "IPO323_matched_otherTEs.tsv"), sep="\t", index=False, float_format="%.4g")
    print(f"matched other TEs: {len(out)} for {len(cases)} cases; per group: " +
          ", ".join(f"{g} {n}" for g, n in out.matched_to_group.value_counts().items()))
    for g, d in out.groupby("matched_to_group"):
        c = cases[cases.case_group == g]
        print(f"  {g}: length median {d.length.median():.0f} vs cases {c.length.median():.0f}; accessory "
              f"{100 * (d.compartment == 'accessory').mean():.0f} % vs {100 * (c.compartment == 'accessory').mean():.0f} %")


if __name__ == "__main__":
    main()
