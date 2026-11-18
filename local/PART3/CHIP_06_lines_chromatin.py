#!/usr/bin/env python3
"""Per-copy chromatin values and profiles of the TE groups in the four IPO323 lines — the ONLY script that reads the
ChIP bigwigs for TE bodies / profiles (CHIP_10 and CHIP_12 read its tables). Values only; every
summary and test is in CHIP_10.

Lines      every line on its own assembly (column "mapping"): WT parent (WT parent assembly = 2wtParent), WT 18C R3
           SC2 (SC2 table of CHIP_03), +dim2 parent and +dim2 18C R2 SC1 (WT-parent copies lifted, CHIP_00d; only copies
           lifted into both +dim2 assemblies, so +dim2 parent vs SC1 stays paired). Used by Fig 3c (profiles), the
           Supp Fig 7 body levels and the body ANCOVA (CHIP_10) and the body peaks (CHIP_12). The +dim2 lines are also
           run on the WT parent assembly (mapping 2wtParent) for the TE-body point of the CHIP_04 flank windows only.
Copies     old passengers (lib_groups subgroups), new insertions (WT SC2 only) and the matched other TEs (CHIP_00c, the
           same copies in every line; group "other TEs").
           copy_id = the WT-parent copy id (pairs a copy across lines); copy = the id on that assembly.
Signal     mean-of-3 log2(ChIP / input) bigwigs, unique and all reads; a bp is kept if the input of the same read
           type >= MIN_INPUT_COV (lib_chip: unique input for unique reads, all-read input for all reads, so the
           all-read values use the multimapping reads on near-identical copies); genome z = (value - genome mean) / genome SD of that line, mapping, mark and
           read type (CHIP_01, lib_chip.norm). Raw log2 ratio kept as *_raw.
Body       per copy and mark: mean over the kept bp of the copy (genome z; NaN if no bp kept); mappable_bp /
           mappable_bp_all = kept bp for unique / all reads.
Profile    groups PROFILE_GROUPS: FLANK bp up / downstream in FLANK_BINS bins + the body in BODY_BINS bins,
           strand-oriented; per copy and bin the mean over kept bp, then mean +- SE over copies (genome z).
Mappability read-based (% uniquely mapped read pairs, lib_chip.read_mappability) where the Euler counts exist (WT parent,
           WT SC2); k-mer (MAP_01) on the WT parent and SC2 assemblies.
Outputs    local/out/CHIP/IPO323_lines_body_per_copy.tsv   line, mapping, copy, copy_id, group, compartment, chrom,
                                                           start, end, strand, length, mappable_bp[_all], <mark>[_all][_raw],
                                                           read_pct_unique, pct_unique_kmer
           local/out/CHIP/IPO323_lines_profiles.tsv        line, mapping, group, read_type, mark, region, bin, x, mean,
                                                           se, n, n_copies
Run (after MAP_01, RNA_02, CHIP_00a-00d, CHIP_01, CHIP_03):  python CHIP_06_lines_chromatin.py   (pyBigWig)
"""
import os
import numpy as np
import pandas as pd
import pyBigWig
import lib_chip as C
import lib_groups

PARENT_FEAT = os.path.join(C.OUT, f"kmer_mappability_{C.WT_P}_k150.tsv")      # MAP_01
SC2_FEAT = os.path.join(C.OUT, "IPO323_SC2_mappability_per_feature.tsv")     # CHIP_03
MATCHED = os.path.join(C.OUT, "IPO323_matched_otherTEs.tsv")                  # CHIP_00c
LIFTED = os.path.join(C.OUT, "IPO323_lifted_copies.tsv")                      # CHIP_00d
NEW, OTHER = "new insertion", "other TEs"
SUBGROUPS = lib_groups.SUBGROUPS
PROFILE_GROUPS = SUBGROUPS + [NEW, OTHER]
COMBOS = [(C.WT_P, "2wtParent", "parent"), (C.WT_E, "2own", "sc2"), (C.D_P, "2own", "lifted"),
          (C.D_E, "2own", "lifted"),           # every line on its own assembly (the WT parent's own = 2wtParent)
          (C.D_P, "2wtParent", "parent"), (C.D_E, "2wtParent", "parent")]   # +dim2 on the WT parent assembly: only for
#                                              the TE-body point of the CHIP_04 flank windows (+dim2 flanks stay there)
FLANK, FLANK_BINS, BODY_BINS = 2000, 20, 30
COLS = ["copy", "copy_id", "group", "compartment", "chrom", "start", "end", "strand", "length", "pct_unique_kmer"]


def feature_sets():
    p = pd.read_csv(PARENT_FEAT, sep="\t")
    matched = set(pd.read_csv(MATCHED, sep="\t")["copy"])
    p["group"] = np.where(p.group == "passenger", lib_groups.subgroup_of(p["copy"]).to_numpy(),
                          np.where(p["copy"].isin(matched), OTHER, None))
    p = p[p.group.notna()].copy()
    p["copy_id"] = p["copy"]
    p["compartment"] = C.compartment(p.chrom)
    parent = p[COLS].reset_index(drop=True)
    s = pd.read_csv(SC2_FEAT, sep="\t", low_memory=False)
    s = s[s.group.isin(SUBGROUPS + [NEW]) | (s.group.eq(OTHER) & s.matched_other_TE.astype(bool))].copy()
    s["compartment"] = C.compartment(s.chrom)
    sc2 = s[COLS].reset_index(drop=True)
    lf = pd.read_csv(LIFTED, sep="\t")
    lf = lf[lf.assembly.isin([C.D_P, C.D_E])]
    both = lf.groupby("copy_id").assembly.nunique().pipe(lambda x: set(x[x == 2].index))
    meta = parent.set_index("copy_id")
    lifted = {}
    for asm in (C.D_P, C.D_E):
        d = lf[(lf.assembly == asm) & lf.copy_id.isin(both) & lf.copy_id.isin(meta.index)].copy()
        d["group"], d["strand"] = d.copy_id.map(meta.group), d.copy_id.map(meta.strand)
        d["compartment"] = d.copy_id.map(meta.compartment)
        d["copy"], d["length"], d["pct_unique_kmer"] = d.copy_id, d.end - d.start + 1, np.nan
        lifted[asm] = d[d.group.notna()][COLS].reset_index(drop=True)
    for k, d in (("parent", parent), ("sc2", sc2), ("lifted +dim2", lifted[C.D_P])):
        print(f"  {k}: " + ", ".join(f"{g} {n}" for g, n in d.group.value_counts().items()))
    return parent, sc2, lifted


def profile_bins(L, strand):
    fb = FLANK // FLANK_BINS
    edges = np.linspace(FLANK, FLANK + L, BODY_BINS + 1).astype(int)
    body = [("body", i, edges[i], max(edges[i + 1], edges[i] + 1)) for i in range(BODY_BINS)]
    up = [("up", i, i * fb, (i + 1) * fb) for i in range(FLANK_BINS)]
    dn = [("down", i, FLANK + L + i * fb, FLANK + L + (i + 1) * fb) for i in range(FLANK_BINS)]
    if strand == "-":
        up, dn = ([("up", i, a, b) for i, (_, _, a, b) in enumerate(reversed(dn))],
                  [("down", i, a, b) for i, (_, _, a, b) in enumerate(reversed(up))])
        body = [("body", i, a, b) for i, (_, _, a, b) in enumerate(reversed(body))]
    return up + body + dn


def run(line, mapping, f):
    inp = {rd: pyBigWig.open(C.input_path(line, mapping, rd)) for rd in C.READS}    # mask per read type
    clen = inp["unique"].chroms()
    bws = {(rd, m): pyBigWig.open(C.bw_path(line, mapping, m, rd)) for rd in C.READS for m in C.MARKS}
    nrm = {(rd, m): C.norm(line, mapping, m, rd) for rd in C.READS for m in C.MARKS}
    vals = {(rd, m): np.full(len(f), np.nan) for rd in C.READS for m in C.MARKS}
    nbp = {rd: np.zeros(len(f), int) for rd in C.READS}
    acc = {}
    for i, r in enumerate(f.itertuples()):
        if r.chrom not in clen:
            continue
        prof = r.group in PROFILE_GROUPS
        fl = FLANK if prof else 0
        a0, b0 = int(r.start) - 1 - fl, int(r.end) + fl
        a, b = max(a0, 0), min(b0, clen[r.chrom])
        if b <= a:
            continue
        pl, pr = a - a0, b0 - b
        L = int(r.end) - int(r.start) + 1
        keeps = {}
        for rd in C.READS:
            keeps[rd] = np.concatenate([np.zeros(pl, bool), np.nan_to_num(np.array(inp[rd].values(r.chrom, a, b),
                                                                                   float)) >= C.MIN_INPUT_COV,
                                        np.zeros(pr, bool)])
            nbp[rd][i] = int(keeps[rd][fl:fl + L].sum())
        for (rd, m), bw in bws.items():
            keep = keeps[rd]
            kb = keep[fl:fl + L]
            v = np.concatenate([np.full(pl, np.nan), np.array(bw.values(r.chrom, a, b), float), np.full(pr, np.nan)])
            v = (v - nrm[(rd, m)][0]) / nrm[(rd, m)][1]                    # genome z
            x = v[fl:fl + L][kb]
            x = x[np.isfinite(x)]
            if len(x):
                vals[(rd, m)][i] = x.mean()
            if prof:
                for reg, j, x0, x1 in profile_bins(L, r.strand):
                    y = v[x0:x1][keep[x0:x1]]
                    y = y[np.isfinite(y)]
                    if len(y):
                        acc.setdefault((r.group, rd, m, reg, j), []).append(y.mean())
    out = f.copy()
    out.insert(0, "mapping", mapping)
    out.insert(0, "line", line)
    out["mappable_bp"], out["mappable_bp_all"] = nbp["unique"], nbp["all"]
    for (rd, m), v in vals.items():
        c = m if rd == "unique" else f"{m}_all"
        out[c] = v
        out[f"{c}_raw"] = v * nrm[(rd, m)][1] + nrm[(rd, m)][0]
    rm = C.read_mappability(line, mapping)
    out["read_pct_unique"] = out["copy"].map(rm) if rm is not None else np.nan
    prof = []
    for (g, rd, m, reg, j), v in acc.items():
        v = np.asarray(v)
        x = {"up": -FLANK + (j + 0.5) * FLANK / FLANK_BINS, "body": (j + 0.5) / BODY_BINS,
             "down": (j + 0.5) * FLANK / FLANK_BINS}[reg]
        prof.append({"line": line, "mapping": mapping, "group": g, "read_type": rd, "mark": m, "region": reg,
                     "bin": j, "x": x, "mean": v.mean(), "se": v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan,
                     "n": len(v), "n_copies": int((f.group == g).sum())})
    return out, prof


def main():
    parent, sc2, lifted = feature_sets()
    bodies, profs = [], []
    for line, mapping, fs in COMBOS:
        f = parent if fs == "parent" else sc2 if fs == "sc2" else lifted[line]
        print(f"  {line} ({mapping}): {len(f)} copies")
        b, p = run(line, mapping, f)
        bodies.append(b)
        profs += p
    pd.concat(bodies, ignore_index=True).to_csv(os.path.join(C.OUT, "IPO323_lines_body_per_copy.tsv"), sep="\t",
                                                index=False, float_format="%.4g")
    pd.DataFrame(profs).sort_values(["line", "mapping", "group", "read_type", "mark", "region", "bin"]).to_csv(
        os.path.join(C.OUT, "IPO323_lines_profiles.tsv"), sep="\t", index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
