#!/usr/bin/env python3
"""IPO323 parents, WT vs +dim2: expressed TE copies, pilot / passenger / other TEs, log2FC, Δ5mC and the fam_1058
expression profile (source tables for Fig 2e-i). Pipeline v2 RNA-seq (data/05_RNAseq/FINAL).

Expressed sets (RNA-seq methods): featureCounts read pairs per TE copy, (i) uniquely mapped pairs on a single copy
  (*.unique.txt) and (ii) all alignments incl. multimappers and overlapping copies (*.all.txt). A copy is expressed in
  a genotype if it has >= MIN_PAIRS read pairs in >= MIN_REPS of 3 replicates: (i) = minimum set, (ii) = maximum set.
Deleted copy: copies in DIM2_ABSENT_BED are absent from the +dim2 genome (reads mapped to the WT-parent assembly can
  still be assigned to them); they are removed from every +dim2 value, from log2FC / Δ5mC and from the profiles.
Two tiers: detection (Supp Fig 6b) = the min / max sets above (>= 1 pair);
  quantification (panels f-h) = >= DE_MIN_CPM (TElocal counts, a conventional cut-off) in >= DE_MIN_REPS of 3
  replicates in either genotype, with a log2FC and a Δ5mC (one copy set, same n in f, g, h); repeated at
  DE_SENSITIVITY_CPM (tests table, column min_cpm). The deleted copy is removed (also from DESeq2, RNA_01).
Groups:
  pilot      fam_1058 copies          passenger  fam_148 / 164 / 1222 copies          other TEs  all other families
log2FC: DESeq2 +dim2 / WT (ashr-shrunk; RNA_01_deseq2_IPO323.R). Δ5mC: +dim2 − WT mean CpG methylation per copy
  (local/out/5mC_parent_TE_per_copy.tsv, copies with >= 5 CpGs in both genotypes).
Profile (Fig 2f; Supp Fig 6 --extra profile): data/05_RNAseq/FINAL/6_profiles (1/NH-weighted sense coverage per 25 bp bin, per million uniquely
  mapped reads, from the pipeline) of the pilot copies that are full length (>= FULL_LEN_FRAC of the consensus),
  aligned at their 3' end and placed on the coordinates of the active copy (PROFILE_REF_FA); summed per replicate,
  mean of the 3 replicates. Regions (5' UTR / ORF1 / ORF2 / 3' end, from the ORFs of the active copy): per-replicate
  summed coverage, +dim2 / WT and Welch t-test on log2. 5mC along the element (mean over the same copies, per bin)
  from the parent bigwigs (lib5mc.PARENT_BW).

Outputs (local/out/RNA/):
  IPO323_TE_copies_expression.tsv       every TE copy: counts summary, min / max set per genotype, group, log2FC, Δ5mC
  IPO323_expressed_copies_per_family.tsv  fam 1058 / 148 / 164 / 1222 (+ all TEs): copies, min and max expressed, WT / +dim2
  IPO323_expressed_copies_overlap.tsv   per group x genotype: copies in each combination of min / max / >= CPM (Venn)
  IPO323_groups_log2FC_5mC.tsv          quantification set used in Fig 2g-i, with group
  IPO323_groups_tests.tsv               per group median / n / Wilcoxon vs 0; Mann-Whitney between groups; Spearman
  IPO323_1058_profile_bins_fullORF.tsv  per genotype, replicate and bin, over the copies of PROFILE_SETS: summed
                                        coverage (all reads 1/NH; unique reads only = coverage_unique); 5mC per bin
  IPO323_1058_profile_regions_fullORF.tsv  per region: WT / +dim2 means, ratio, Welch P
Run (after RNA_01_deseq2_IPO323.R and 5mC_02_parent_TE_copies.py): python RNA_02_TE_expression_IPO323.py
"""
import os
import re
import numpy as np
import pandas as pd
from scipy import stats
import lib5mc as L

RNA = f"{L.WP2}/data/05_RNAseq/FINAL"
FC_DIR = f"{RNA}/5_featureCounts/IPO323_WT_parent"
PROFILE_DIR = f"{RNA}/6_profiles/IPO323_WT_parent/ZYMTRI_2023_FAMILY_1058"
DESEQ = os.path.join(L.LOCAL_OUT, "RNA", "deseq2_IPO323_dim2_vs_WT_parent.tsv")
MC_COPIES = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_per_copy.tsv")
DIM2_ABSENT_BED = f"{L.WP2}/dim2_absent.bed"
TE_LIBRARY = f"{L.WP2}/data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta"
# active copy: from LINE_01_insertions.py (v3 insertions); falls back to the earlier PART2 output if not run yet
PROFILE_REF_FA = f"{L.LOCAL_OUT}/LINEs/05.LINEs.1_3prime_fam1058_representative.fa"
if not os.path.exists(PROFILE_REF_FA):
    PROFILE_REF_FA = f"{L.WP2}/FINAL/PART2/TE_LINEs/05.LINEs.1_3prime_fam1058_representative.fa"
OUT = os.path.join(L.LOCAL_OUT, "RNA")

GENOTYPES = {"WT": "IPO323_WT_parent", "+dim2": "IPO323_dim2_parent"}
REPS = ["R1", "R2", "R3"]
MIN_PAIRS = 1            # expressed: >= this many read pairs ...
MIN_REPS = 2             # ... in >= this many of the 3 replicates
EXCLUDE_DELETED = False  # True: copies in DIM2_ABSENT_BED are removed from +dim2 values; False: kept (its reads are split
                         # with its identical copies by the EM anyway)
PILOT_FAM, PASSENGER_FAMS = "1058", ["148", "164", "1222"]
# copies for log2FC / Δ5mC (Fig 2g-i): quantification set, stricter than the detection sets (Supp Fig 6b)
DE_MIN_CPM = 1.0         # >= this CPM (TElocal counts / all counted reads of the sample x 1e6) ...
DE_MIN_REPS = 2          # ... in >= this many of the 3 replicates, in EITHER genotype (no selection on WT only)
DE_SENSITIVITY_CPM = [0.5]   # same tests repeated at these thresholds (sensitivity, IPO323_groups_tests.tsv)
DE_REQUIRE_UNIQUE = False    # True: copy must also be in the min set (unique reads); off -> identical copies are kept
# profile: copy set(s) the profile is built for -> IPO323_1058_profile_*<suffix>.tsv.
# "full_ORF" = the expressed copies with full ORF1 + ORF2 ("potentially active", LINE_03 rule; the 5 copies of
# Supp Fig 8), read from LINE_05 (FULL_ORF_TAB); skipped with a note until LINE_05 has been run (LINE_05 needs this
# script first). This is the only set used by a figure (Fig 2f = 5mC along these copies; Supp Fig 6 --extra profile
# = the same copies with the unique-read coverage). The two earlier sets are kept in profile() and can be switched
# back on here: "fh" (suffix "") = the pilot copies of the Fig 2g-i set, "max_WT" (suffix "_maxWT") = full-length
# pilot copies of the WT maximum set, with the copy deleted in +dim2 removed.
PROFILE_SETS = {"full_ORF": "_fullORF"}
FULL_ORF_TAB = os.path.join(L.LOCAL_OUT, "LINEs", "fam1058_expressed", "fam1058_expressed_copies.tsv")
FULL_LEN_FRAC = 0.9      # profile: copies >= this fraction of the fam_1058 consensus
MIN_ORF_AA = 100         # ORFs of the active copy (regions)
BIN_BP = 25              # profile bin size (as in the pipeline's 6_profiles)
STOPS = {"TAA", "TAG", "TGA"}
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def fam_of(name):
    m = re.search(r"family_(\d+)", str(name), re.I)
    return m.group(1) if m else ""


def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf).upper()))
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf).upper()))
    return recs


def sense_orfs(seq, min_aa):
    out = []
    for fr in range(3):
        cod = [seq[i:i + 3] for i in range(fr, len(seq) - 2, 3)]
        atg = None
        for ci, c in enumerate(cod + ["TAA"]):
            if c in STOPS:
                if atg is not None and ci - atg >= min_aa:
                    out.append((fr + 3 * atg, fr + 3 * ci + 3, ci - atg))      # 0-based start, end (incl. stop), aa
                atg = None
            elif c == "ATG" and atg is None:
                atg = ci
    return out


def fc_matrix(kind):
    """copy -> read pairs per sample (featureCounts *.{unique,all}.txt)."""
    cols = {}
    meta = None
    for g, pre in GENOTYPES.items():
        for r in REPS:
            t = pd.read_csv(f"{FC_DIR}/{pre}_{r}.{kind}.txt", sep="\t", comment="#")
            if meta is None:
                meta = t[["Geneid", "Chr", "Start", "End", "Strand", "Length"]].set_index("Geneid")
            cols[f"{g}|{r}"] = t.set_index("Geneid").iloc[:, -1]
    return meta, pd.DataFrame(cols)


def deleted_copies(meta):
    if not os.path.exists(DIM2_ABSENT_BED):
        print(f"  NOTE: {DIM2_ABSENT_BED} not found -> no copy treated as deleted in +dim2")
        return set()
    out = set()
    for line in open(DIM2_ABSENT_BED):
        f = line.split()
        if len(f) < 3:
            continue
        c, a, b = f[0], int(f[1]), int(f[2])
        hit = meta[(meta.Chr == c) & (meta.Start - 1 < b) & (meta.End > a)]
        out |= set(hit.index)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    meta, uniq = fc_matrix("unique")
    _, alln = fc_matrix("all")
    meta = meta.copy()
    meta["family"] = [fam_of(i) for i in meta.index]
    deleted = deleted_copies(meta) if EXCLUDE_DELETED else set()
    print(f"copies deleted in +dim2 (excluded from +dim2 values, log2FC, Δ5mC, profiles): {sorted(deleted)}")
    tab = meta.copy()
    for g in GENOTYPES:
        for kind, m in (("min", uniq), ("max", alln)):
            n_ok = (m[[f"{g}|{r}" for r in REPS]] >= MIN_PAIRS).sum(axis=1)
            tab[f"{kind}_{g}"] = n_ok >= MIN_REPS
        tab[f"pairs_unique_{g}"] = uniq[[f"{g}|{r}" for r in REPS]].mean(axis=1)
        tab[f"pairs_all_{g}"] = alln[[f"{g}|{r}" for r in REPS]].mean(axis=1)
    tab["deleted_in_dim2"] = tab.index.isin(deleted)
    for k in ("min", "max"):
        tab.loc[tab.deleted_in_dim2, f"{k}_+dim2"] = False
    tab["group"] = np.where(tab.family == PILOT_FAM, "pilot",
                            np.where(tab.family.isin(PASSENGER_FAMS), "passenger", "other TEs"))

    # log2FC (DESeq2) and Δ5mC; CPM per sample from the TElocal counts in the DESeq2 table
    if os.path.exists(DESEQ):
        de_all = pd.read_csv(DESEQ, sep="\t")
        smp = {g: [f"{pre}_{r}" for r in REPS] for g, pre in GENOTYPES.items()}
        lib = de_all[smp["WT"] + smp["+dim2"]].sum()
        de = de_all[de_all["type"] == "TE"].set_index("copy")
        for c in ("log2FC_shrunk", "log2FC", "padj", "baseMean"):
            tab[c] = tab.index.map(de[c])
        for g in GENOTYPES:
            cpm = de[smp[g]] / lib[smp[g]] * 1e6
            for r, col in zip(REPS, smp[g]):
                tab[f"cpm_{g}_{r}"] = tab.index.map(cpm[col])
    else:
        print(f"  NOTE: {DESEQ} not found (run RNA_01_deseq2_IPO323.R) -> no log2FC")
        tab["log2FC_shrunk"] = np.nan
        for g in GENOTYPES:
            for r in REPS:
                tab[f"cpm_{g}_{r}"] = np.nan
    mc = pd.read_csv(MC_COPIES, sep="\t")
    mc = mc[(mc.strain == "IPO323") & mc.paired.astype(bool)]
    mc_key = {(c, s + 1, e): (w, m, d) for c, s, e, w, m, d in
              zip(mc.chrom, mc.start, mc.end, mc.meth_wt, mc.meth_mut, mc.delta_mut_wt)}
    vals = [mc_key.get((c, s, e), (np.nan, np.nan, np.nan)) for c, s, e in zip(tab.Chr, tab.Start, tab.End)]
    tab["meth_WT"], tab["meth_dim2"], tab["delta5mC"] = zip(*vals)
    tab.loc[tab.deleted_in_dim2, ["log2FC_shrunk", "delta5mC", "meth_dim2"]] = np.nan
    tab.index.name = "copy"
    tab.reset_index().to_csv(os.path.join(OUT, "IPO323_TE_copies_expression.tsv"), sep="\t", index=False,
                             float_format="%.5g")

    # Supp Fig 6b: copies per family / group: all copies, detection sets (min, max) and the quantification rule
    # (>= DE_MIN_CPM in >= DE_MIN_REPS replicates of that genotype, TElocal counts)
    for g in GENOTYPES:
        tab[f"cpm_ok_{g}"] = (tab[[f"cpm_{g}_{r}" for r in REPS]] >= DE_MIN_CPM).sum(axis=1) >= DE_MIN_REPS
        tab[f"cpm_raw_{g}"] = tab[f"cpm_ok_{g}"] & ~(tab.deleted_in_dim2 if g == "+dim2" else False)   # for the Venn
        if DE_REQUIRE_UNIQUE:                                   # quantified = >= CPM AND unique-supported (nested in min)
            tab[f"cpm_ok_{g}"] &= tab[f"min_{g}"]
    tab.loc[tab.deleted_in_dim2, "cpm_ok_+dim2"] = False
    rows = []
    units = [("family", f, tab.family == f) for f in [PILOT_FAM] + PASSENGER_FAMS] + \
            [("group", "pilot", tab.group == "pilot"), ("group", "passenger", tab.group == "passenger"),
             ("group", "all TEs", pd.Series(True, index=tab.index))]
    for level, name, m in units:
        sub = tab[m]
        for g in GENOTYPES:
            n_copies = int(len(sub) - (sub.deleted_in_dim2.sum() if g == "+dim2" else 0))
            rows.append({"level": level, "family": name, "genotype": g, "copies": n_copies,
                         "min_expressed": int(sub[f"min_{g}"].sum()), "max_expressed": int(sub[f"max_{g}"].sum()),
                         f"cpm{DE_MIN_CPM:g}_expressed": int(sub[f"cpm_ok_{g}"].sum()),
                         "cpm_not_in_min": int((sub[f"cpm_ok_{g}"] & ~sub[f"min_{g}"]).sum())})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "IPO323_expressed_copies_per_family.tsv"), sep="\t", index=False)
    # overlap of min / max / >= CPM (CPM without the min requirement) per group and genotype (Venn version)
    vrows = []
    for level, name, m in units:
        for g in GENOTYPES:
            sg = tab[m & ~tab.deleted_in_dim2] if g == "+dim2" else tab[m]
            a, b, c = sg[f"min_{g}"], sg[f"max_{g}"], sg[f"cpm_raw_{g}"]
            for ka in (True, False):
                for kb in (True, False):
                    for kc in (True, False):
                        vrows.append({"level": level, "family": name, "genotype": g, "copies": len(sg),
                                      "min": ka, "max": kb, f"cpm{DE_MIN_CPM:g}": kc,
                                      "n": int(((a == ka) & (b == kb) & (c == kc)).sum())})
    pd.DataFrame(vrows).to_csv(os.path.join(OUT, "IPO323_expressed_copies_overlap.tsv"), sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))

    # panels f-h: quantification set = >= DE_MIN_CPM in >= DE_MIN_REPS replicates of either genotype, with a log2FC
    # (passed the DESeq2 input filter) and a Δ5mC (>= 5 CpGs in both genotypes); deleted copy removed. One set for
    # f, g and h (same n).
    def de_set(thr):
        ok = np.zeros(len(tab), bool)
        for g in GENOTYPES:
            ok |= (tab[[f"cpm_{g}_{r}" for r in REPS]] >= thr).sum(axis=1).to_numpy() >= DE_MIN_REPS
        ok &= tab.log2FC_shrunk.notna().to_numpy() & tab.delta5mC.notna().to_numpy() & ~tab.deleted_in_dim2.to_numpy()
        if DE_REQUIRE_UNIQUE:
            ok &= (tab["min_WT"] | tab["min_+dim2"]).to_numpy()
        return tab[ok].reset_index()

    sel = de_set(DE_MIN_CPM)
    print(f"\nf-h copy set (>= {DE_MIN_CPM} CPM in >= {DE_MIN_REPS}/3, either genotype, log2FC + Δ5mC, "
          f"unique support {'required' if DE_REQUIRE_UNIQUE else 'not required'}):\n"
          f"{sel.group.value_counts().to_string()}")
    sel[["copy", "family", "group", "Chr", "Start", "End", "Length", "log2FC_shrunk", "log2FC", "padj", "meth_WT",
         "meth_dim2", "delta5mC", "min_WT", "min_+dim2", "max_WT", "max_+dim2"]].to_csv(
        os.path.join(OUT, "IPO323_groups_log2FC_5mC.tsv"), sep="\t", index=False, float_format="%.5g")
    trows = []
    for thr in [DE_MIN_CPM] + DE_SENSITIVITY_CPM:
        trows += group_tests(de_set(thr), thr)
    pd.DataFrame(trows).to_csv(os.path.join(OUT, "IPO323_groups_tests.tsv"), sep="\t", index=False,
                               float_format="%.4g")
    print(pd.DataFrame(trows).to_string(index=False))
    for pset, suffix in PROFILE_SETS.items():
        profile(tab, sel, pset, suffix)


def group_tests(sel, thr):
    trows = []
    groups = ["pilot", "passenger", "other TEs"]
    for var in ("log2FC_shrunk", "delta5mC"):
        for g in groups:
            v = sel.loc[sel.group == g, var].dropna()
            trows.append({"variable": var, "comparison": f"{g} vs 0", "n": len(v), "median": v.median(),
                          "P": stats.wilcoxon(v).pvalue if len(v) >= 3 and (v != 0).any() else np.nan,
                          "test": "Wilcoxon signed-rank"})
        for a, b in (("pilot", "passenger"), ("pilot", "other TEs"), ("passenger", "other TEs")):
            va, vb = sel.loc[sel.group == a, var].dropna(), sel.loc[sel.group == b, var].dropna()
            trows.append({"variable": var, "comparison": f"{a} vs {b}", "n": f"{len(va)} / {len(vb)}",
                          "median": va.median() - vb.median(),
                          "P": stats.mannwhitneyu(va, vb).pvalue if len(va) and len(vb) else np.nan,
                          "test": "Mann-Whitney (median = difference of medians)"})
    both = sel.dropna(subset=["log2FC_shrunk", "delta5mC"])
    rho, p = stats.spearmanr(both.delta5mC, both.log2FC_shrunk) if len(both) > 2 else (np.nan, np.nan)
    trows.append({"variable": "log2FC_shrunk ~ delta5mC", "comparison": "all copies of the set", "n": len(both),
                  "median": rho, "P": p, "test": "Spearman (median column = rho)"})
    pp = both[both.group.isin(["pilot", "passenger"])]
    rho, p = stats.spearmanr(pp.delta5mC, pp.log2FC_shrunk) if len(pp) > 2 else (np.nan, np.nan)
    trows.append({"variable": "log2FC_shrunk ~ delta5mC", "comparison": "pilot + passenger", "n": len(pp),
                  "median": rho, "P": p, "test": "Spearman (median column = rho)"})
    for r in trows:
        r["min_cpm"] = thr
    return trows


def profile(tab, sel, pset, suffix):

    # Fig 2f / Supp Fig 6 --extra profile: fam_1058 profile
    lib = dict(read_fasta(TE_LIBRARY))
    cons_len = next(len(s) for h, s in lib.items() if fam_of(h) == PILOT_FAM)
    ref = read_fasta(PROFILE_REF_FA)[0][1]
    ref_len = len(ref)
    orfs = sorted(sense_orfs(ref, MIN_ORF_AA), key=lambda o: -o[2])
    orf2 = orfs[0]
    orf1 = max((o for o in orfs if o[0] < orf2[0] and o[1] <= orf2[0] + 100), key=lambda o: o[2], default=None)
    regions = {"5' UTR": (0, orf1[0] if orf1 else orf2[0]), "ORF1": (orf1[0], orf1[1]) if orf1 else None,
               "ORF2": (orf2[0], orf2[1]), "3' end": (orf2[1], ref_len)}
    regions = {k: v for k, v in regions.items() if v}
    # profile copies: pset "fh" -> the pilot copies of the quantification set (same copies as Fig 2g-i);
    # "max_WT" -> pilot copies of the WT maximum set (deleted copy removed); "full_ORF" -> the expressed copies with
    # full ORF1 + ORF2 (LINE_05; includes the copy deleted in +dim2, as "fh"). Full length only (FULL_LEN_FRAC).
    if pset == "fh":
        pilot = set(sel.loc[sel.group == "pilot", "copy"])
    elif pset == "full_ORF":
        if not os.path.exists(FULL_ORF_TAB):
            print(f"  NOTE: {FULL_ORF_TAB} not found (run LINE_05, then this script again) -> no full_ORF profile")
            return
        fo = pd.read_csv(FULL_ORF_TAB, sep="\t")
        pilot = set(fo.loc[fo.potentially_active.astype(str).eq("True"), "copy_rna"])
    else:
        pilot = set(tab.index[(tab.group == "pilot") & tab["max_WT"] & ~tab.deleted_in_dim2])
    prof_rows = []
    for g, pre in GENOTYPES.items():
        for r in REPS:
            p_ = pd.read_csv(f"{PROFILE_DIR}/{pre}_{r}.tsv", sep="\t")
            p_ = p_[p_["copy"].isin(pilot) & (p_.copy_len >= FULL_LEN_FRAC * cons_len)]
            p_ = p_.assign(pos=(ref_len - p_.from3p) // BIN_BP * BIN_BP)  # aligned at the 3' end, common 25-bp grid
            s_ = p_.groupby("pos")[["nh_sense", "unique_sense"]].sum()
            for pos, v in s_.iterrows():
                prof_rows.append({"genotype": g, "replicate": r, "pos": pos, "coverage": v.nh_sense,
                                  "coverage_unique": v.unique_sense, "n_copies": p_["copy"].nunique()})
    prof = pd.DataFrame(prof_rows)
    # 5mC per bin along the same copies (transcript orientation, 3'-aligned): mean over the copies of the set, from
    # the one PacBio library per genotype -- the replicate column applies to the RNA coverage only
    try:
        import pyBigWig
        cps = pd.read_csv(f"{PROFILE_DIR}/{GENOTYPES['WT']}_R1.tsv", sep="\t")
        cps = cps[cps["copy"].isin(pilot) & (cps.copy_len >= FULL_LEN_FRAC * cons_len)]
        bw = L.status_files("IPO323")
        mrows = []
        for g, st in (("WT", "-dim2"), ("+dim2", "+dim2")):
            b = pyBigWig.open(bw[st])
            for r in cps.itertuples():
                s0, e0 = int(r.start), int(r.end)
                bs = BIN_BP
                a = (s0 + r.from5p) if r.strand == "+" else (e0 - r.from5p - bs)
                v = b.stats(r.chrom, max(a, 0), max(a, 0) + bs, type="mean")[0]
                mrows.append({"genotype": g, "pos": (ref_len - r.from3p) // BIN_BP * BIN_BP, "meth": v})
            b.close()
        meth = pd.DataFrame(mrows).dropna().groupby(["genotype", "pos"]).meth.mean().rename("meth_mean").reset_index()
        prof = prof.merge(meth, on=["genotype", "pos"], how="left")
    except Exception as ex:                                              # pyBigWig missing / bigwig not found
        print(f"  NOTE: 5mC along the element not computed ({ex})")
    prof.to_csv(os.path.join(OUT, f"IPO323_1058_profile_bins{suffix}.tsv"), sep="\t", index=False, float_format="%.5g")
    reg_rows = []
    for name, (a, b) in regions.items():
        per = prof[(prof.pos >= a) & (prof.pos < b)].groupby(["genotype", "replicate"]).coverage.sum()
        w, d = per.get("WT", pd.Series(dtype=float)), per.get("+dim2", pd.Series(dtype=float))
        p = stats.ttest_ind(np.log2(d + 1e-6), np.log2(w + 1e-6), equal_var=False).pvalue if len(w) > 1 and len(d) > 1 \
            else np.nan
        pu = prof[(prof.pos >= a) & (prof.pos < b)].groupby(["genotype", "replicate"]).coverage_unique.sum()
        wu, du = pu.get("WT", pd.Series(dtype=float)), pu.get("+dim2", pd.Series(dtype=float))
        reg_rows.append({"region": name, "start": a, "end": b, "WT_mean": w.mean(), "dim2_mean": d.mean(),
                         "dim2_over_WT": d.mean() / w.mean() if w.mean() else np.nan, "welch_P_log2": p,
                         "WT_mean_unique": wu.mean(), "dim2_mean_unique": du.mean(),
                         "dim2_over_WT_unique": du.mean() / wu.mean() if wu.mean() else np.nan})
    reg = pd.DataFrame(reg_rows)
    reg.to_csv(os.path.join(OUT, f"IPO323_1058_profile_regions{suffix}.tsv"), sep="\t", index=False, float_format="%.4g")
    print(f"\nProfile [{pset}]: {prof['n_copies'].max()} full-length pilot copies (consensus {cons_len} bp, active copy "
          f"{ref_len} bp)\n{reg.to_string(index=False)}\nWrote {OUT}")


if __name__ == "__main__":
    main()
