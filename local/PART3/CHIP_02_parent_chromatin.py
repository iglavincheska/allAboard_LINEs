#!/usr/bin/env python3
"""Chromatin (ChIP-seq) of the passenger copies in the IPO323 parents, all mapped on the IPO323 WT parent assembly
(Supp Fig 10).

Signal       WT-parent and +dim2-parent mean log2(ChIP / input) bigwigs (mean of 3 replicates, uniquely mapped reads,
             Both all-read and uniquely mapped mean log2-ratio tracks are summarized. Each mode uses its matching
             1x-normalized input track; bins / features below MIN_INPUT_COV are left out (NaN).
Features     from MAP_01 (k-mer mappability table): TE copies grouped passenger (fam_148 / 164 / 1222), pilot
             (fam_1058), other TEs; genes.
Subgroups    passenger copies split (lib_groups: RNA_02 expressed_* + passenger_5mC_class) into not expressed, expressed with
             a 5mC gain in +dim2 and expressed without; profiles and group tests for all passengers and per subgroup.
Profiles     passenger and other TE copies, strand-oriented: FLANK bp up- / downstream in FLANK_BINS bins + the body
             scaled to BODY_BINS bins; per bin the mean over copies (copies with too little input in that bin left
             out), SE. Profiles are written for all and uniquely mapped reads. Passenger profiles are split into the
             three RNA / 5mC subgroups; the other-TE profile is a reproducible random subset of 200 copies.
Body means   per feature and line / mark: mean log2 ratio over the feature (if input coverage >= MIN_INPUT_COV).
Signal       raw log2(ChIP / input); no genome-mean normalization.
Group tests  per mark and group: WT vs +dim2 per feature, paired Wilcoxon; group means with 95 % CI. Passenger
             subgroups and all other-TE copies, using uniquely mapped reads: Kruskal-Wallis omnibus and pairwise
             Mann-Whitney U tests per mark and line, BH-adjusted across all pairwise tests. Because chromatin (above
             all H3K27me3) differs strongly between core and accessory chromosomes (>= ACCESSORY_FROM) and the groups
             differ in how many copies sit on accessory chromosomes, the pairwise tests are also run stratified by
             compartment: van Elteren test (stratified Wilcoxon rank-sum, weights 1 / (n_stratum + 1)) -> P_stratified
             (BH -> P_stratified_BH), plus Mann-Whitney within core and within accessory (P_core, P_accessory, BH).
             Group summaries also give the median with a bootstrap 95 % CI (N_BOOT resamples).
Mappability  k-mer (MAP_01) and, if present, read-based (Euler CHIP_00b_read_mappability.slurm output
             read_mappability_2wtParent_IPO323_WT_parent.tsv in local/out/CHIP/): % of the read pairs on a feature that
             are uniquely mapped (MAPQ >= 30), summed over the ChIP replicates and the input of each line.
Outputs      local/out/CHIP/IPO323_parents_chip_per_feature.tsv      per feature: group, length, k-mer mappability,
                                                                     read mappability (per line), input coverage and
                                                                     body log2 ratio per line x mark
             local/out/CHIP/IPO323_parents_passenger_profiles.tsv    set (all / subgroup), line, read type, mark,
                                                                     region, bin, x, mean, se, n
             local/out/CHIP/IPO323_parents_chip_groups.tsv           group, mark, line, unique-read and all-read
                                                                     means / CI, paired Wilcoxon on unique reads
             local/out/CHIP/IPO323_parents_chip_group_pairwise.tsv   passenger subgroup pairwise tests (unstratified,
                                                                     stratified by core / accessory, per compartment)
Needs        pyBigWig.  Run (after MAP_01, RNA_02, CHIP_00b): python CHIP_02_parent_chromatin.py
"""
import os
from itertools import combinations
import numpy as np
import pandas as pd
import pyBigWig
from scipy import stats

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
BW = f"{WP2}/data/08_ChIPseq/FINAL/2wtParent/4_bigwig"
REF = "IPO323_WT_parent"
KMER_TAB = os.path.join(OUT, f"kmer_mappability_{REF}_k150.tsv")
READ_MAP = os.path.join(OUT, f"read_mappability_2wtParent_{REF}.tsv")
LINES = {"WT": "IPO323_WT_parent", "+dim2": "IPO323_dim2_parent"}
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
GROUPS = ["passenger", "pilot", "other TEs", "gene"]
# passenger subgroups (lib_groups, RNA_02): expressed = >= 1 CPM in >= 2/3 replicates, WT or +dim2; split by the 5mC
# gain in +dim2 (Δ5mC > 10 points); not expressed = expressed in neither; expressed without a Δ5mC = no subgroup
SUBGROUPS = ["passenger: not expressed", "passenger: expressed, 5mC gain", "passenger: expressed, no 5mC gain"]
FLANK = 2000
FLANK_BINS = 20
BODY_BINS = 30
MIN_INPUT_COV = 0.25      # unique input coverage (1x-normalised) below which a bin / feature counts as unmappable
ACCESSORY_FROM = 14      # chromosomes >= 14 = accessory
N_BOOT = 2000            # bootstrap resamples for the median CI
BOOT_SEED = 1
OTHER_TE_PROFILE_N = 200
OTHER_TE_PROFILE_SEED = 0


def bins_for(chrom, s, e, strand, clen):
    """(region, index, start, end) of the flank and body bins of a feature, in transcript orientation."""
    fb = FLANK // FLANK_BINS
    edges = np.linspace(s, e, BODY_BINS + 1).astype(int)
    body = [("body", i, edges[i], max(edges[i + 1], edges[i] + 1)) for i in range(BODY_BINS)]
    up = [("up", i, s - FLANK + i * fb, s - FLANK + (i + 1) * fb) for i in range(FLANK_BINS)]
    dn = [("down", i, e + i * fb, e + (i + 1) * fb) for i in range(FLANK_BINS)]
    if strand == "-":                                           # reverse: downstream becomes upstream
        up, dn = ([("up", i, a, b) for i, (_, _, a, b) in enumerate(reversed(dn))],
                  [("down", i, a, b) for i, (_, _, a, b) in enumerate(reversed(up))])
        body = [("body", i, a, b) for i, (_, _, a, b) in enumerate(reversed(body))]
    return [(r, i, max(a, 0), min(b, clen)) for r, i, a, b in up + body + dn if min(b, clen) > max(a, 0)]


def bh(p):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q = p[ok]
        o = np.argsort(q)
        a = np.minimum.accumulate((q[o] * len(q) / np.arange(1, len(q) + 1))[::-1])[::-1]
        r = np.empty_like(q)
        r[o] = np.minimum(a, 1)
        out[ok] = r
    return out


def median_ci(v, rng):
    v = np.asarray(v, float)
    if len(v) < 2:
        return np.nan, np.nan
    b = np.median(rng.choice(v, (N_BOOT, len(v)), replace=True), axis=1)
    return tuple(np.percentile(b, [2.5, 97.5]))


def van_elteren(a, b, sa, sb):
    """stratified Wilcoxon rank-sum (van Elteren): values a, b with strata labels sa, sb -> two-sided P."""
    num = var = 0.0
    used = 0
    for st in set(sa) | set(sb):
        x, y = a[sa == st], b[sb == st]
        if not len(x) or not len(y):
            continue
        z = np.concatenate([x, y])
        N = len(z)
        rk = stats.rankdata(z)
        W = rk[:len(x)].sum()
        _, t = np.unique(z, return_counts=True)
        tie = (t ** 3 - t).sum() / (N * (N - 1)) if N > 1 else 0
        v = len(x) * len(y) / 12 * ((N + 1) - tie)
        w = 1 / (N + 1)
        num += w * (W - len(x) * (N + 1) / 2)
        var += w ** 2 * v
        used += 1
    if not used or var <= 0:
        return np.nan
    return 2 * stats.norm.sf(abs(num / np.sqrt(var)))


def main():
    f = pd.read_csv(KMER_TAB, sep="\t")
    f = f[f.group.isin(GROUPS)].reset_index(drop=True)
    f["subgroup"] = pd.Series([None] * len(f), dtype=object)
    f["compartment"] = np.where(f.chrom.str.extract(r"^(\d+)")[0].astype(float) >= ACCESSORY_FROM,
                                "accessory", "core")
    import lib_groups                              # RNA_02: not expressed / expressed + 5mC gain / no gain
    isp = f.group == "passenger"
    f.loc[isp, "subgroup"] = lib_groups.subgroup_of(f.loc[isp, "copy"]).to_numpy()
    print(f"passenger subgroups: {f.loc[isp, 'subgroup'].value_counts(dropna=False).to_dict()}")
    bws = {(mode, g, m): pyBigWig.open(f"{BW}/{ln}_{m}_mean.{mode}.log2ratio.bw")
           for mode in ("unique", "all") for g, ln in LINES.items() for m in MARKS}
    inp = {(mode, g): pyBigWig.open(f"{BW}/{ln}_input.{mode}.1x.bw")
           for mode in ("unique", "all") for g, ln in LINES.items()}
    clen = bws[("unique", "WT", MARKS[0])].chroms()
    # body means for every feature
    for mode in ("unique", "all"):
        suffix = "" if mode == "unique" else "_all"
        for g in LINES:
            input_cov = np.array([inp[(mode, g)].stats(r.chrom, r.start - 1, r.end, type="mean")[0]
                                  for r in f.itertuples()], float)
            if mode == "unique":
                f[f"input_cov_{g}"] = input_cov
            for m in MARKS:
                v = np.array([bws[(mode, g, m)].stats(r.chrom, r.start - 1, r.end, type="mean")[0]
                              for r in f.itertuples()], float)
                v[~(np.nan_to_num(input_cov, nan=0) >= MIN_INPUT_COV)] = np.nan
                f[f"{m}{suffix}_{g}"] = v
    if os.path.exists(READ_MAP):                                # read-based mappability per line (ChIP + input)
        rm = pd.read_csv(READ_MAP, sep="\t")
        for g, ln in LINES.items():
            x = rm[rm["sample"].str.startswith(ln)].groupby("feature")[["pairs_all", "pairs_unique"]].sum()
            f[f"read_pct_unique_{g}"] = f["copy"].map(100 * x.pairs_unique / x.pairs_all.replace(0, np.nan))
            f[f"read_pairs_all_{g}"] = f["copy"].map(x.pairs_all)
    else:
        print(f"  NOTE: {READ_MAP} not found (Euler CHIP_read_mappability.slurm) -> k-mer mappability only")
    f.to_csv(os.path.join(OUT, "IPO323_parents_chip_per_feature.tsv"), sep="\t", index=False, float_format="%.4g")

    # profiles of passenger copies (all and per subgroup) and a reproducible other-TE subset
    passengers = f[f.group == "passenger"]
    other_tes = f[f.group == "other TEs"]
    other_te_copies = other_tes["copy"].drop_duplicates().sort_values()
    if len(other_te_copies) < OTHER_TE_PROFILE_N:
        raise ValueError(f"Need at least {OTHER_TE_PROFILE_N} other-TE copies for the profile; "
                         f"found {len(other_te_copies)}")
    sampled_copies = set(other_te_copies.sample(n=OTHER_TE_PROFILE_N, random_state=OTHER_TE_PROFILE_SEED))
    other_te_sample = other_tes[other_tes["copy"].isin(sampled_copies)]
    p = pd.concat([passengers, other_te_sample])
    rows = []
    for mode in ("unique", "all"):
        for g in LINES:
            acc = {}
            for r in p.itertuples():
                sets = [r.group] + ([r.subgroup] if isinstance(r.subgroup, str) else [])
                for reg, i, a, b in bins_for(r.chrom, r.start - 1, r.end, r.strand, clen[r.chrom]):
                    ic = inp[(mode, g)].stats(r.chrom, a, b, type="mean")[0]
                    if ic is None or ic < MIN_INPUT_COV:
                        continue
                    for m in MARKS:
                        v = bws[(mode, g, m)].stats(r.chrom, a, b, type="mean")[0]
                        if v is not None:
                            for st in sets:
                                acc.setdefault((st, m, reg, i), []).append(v)
            for (st, m, reg, i), v in acc.items():
                v = np.asarray(v)
                x = {"up": -FLANK + (i + 0.5) * FLANK / FLANK_BINS, "body": (i + 0.5) / BODY_BINS,
                     "down": (i + 0.5) * FLANK / FLANK_BINS}[reg]
                rows.append({"set": st, "line": g, "read_type": mode, "mark": m, "region": reg, "bin": i,
                             "x": x, "mean": v.mean(),
                             "se": v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan, "n": len(v)})
    pd.DataFrame(rows).sort_values(["set", "line", "mark", "region", "bin"]).to_csv(
        os.path.join(OUT, "IPO323_parents_passenger_profiles.tsv"), sep="\t", index=False, float_format="%.5g")

    # group summaries + paired tests
    rows = []
    rng = np.random.default_rng(BOOT_SEED)
    for grp in GROUPS[:1] + SUBGROUPS + GROUPS[1:]:
        x = f[(f.group == grp) | (f.subgroup == grp)]
        if not len(x):
            continue
        for m in MARKS:
            a, b = x[f"{m}_WT"], x[f"{m}_+dim2"]
            a_all, b_all = x[f"{m}_all_WT"], x[f"{m}_all_+dim2"]
            ok = a.notna() & b.notna()
            P = stats.wilcoxon(a[ok], b[ok]).pvalue if ok.sum() > 1 else np.nan
            for g, v, v_all in (("WT", a.dropna(), a_all.dropna()), ("+dim2", b.dropna(), b_all.dropna())):
                se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
                se_all = v_all.std(ddof=1) / np.sqrt(len(v_all)) if len(v_all) > 1 else np.nan
                mlo, mhi = median_ci(v.to_numpy(), rng)
                alo, ahi = median_ci(v_all.to_numpy(), rng)
                rows.append({"group": grp, "mark": m, "line": g, "n": len(v), "n_total": len(x), "mean": v.mean(),
                             "ci95_low": v.mean() - 1.96 * se, "ci95_high": v.mean() + 1.96 * se,
                             "all_n": len(v_all), "all_mean": v_all.mean(),
                             "all_ci95_low": v_all.mean() - 1.96 * se_all,
                             "all_ci95_high": v_all.mean() + 1.96 * se_all,
                             "median": v.median(), "median_ci95_low": mlo, "median_ci95_high": mhi,
                             "all_median": v_all.median(), "all_median_ci95_low": alo, "all_median_ci95_high": ahi,
                             "n_paired": int(ok.sum()),
                             "median_dim2_minus_WT": float((b[ok] - a[ok]).median()) if ok.any() else np.nan,
                             "P_paired_wilcoxon": P})
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(OUT, "IPO323_parents_chip_groups.tsv"), sep="\t", index=False, float_format="%.4g")

    # Compare passenger subgroups with each other and all other TEs, separately for each mark and line.
    pair_rows = []
    comparison_groups = SUBGROUPS + ["other TEs"]
    for g in LINES:
        for m in MARKS:
            sel = {group: (f.group == group) if group == "other TEs" else (f.subgroup == group)
                   for group in comparison_groups}
            values = {group: f.loc[sel[group], f"{m}_{g}"].dropna() for group in comparison_groups}
            comp = {group: f.loc[values[group].index, "compartment"].to_numpy() for group in comparison_groups}
            valid = [v for v in values.values() if len(v)]
            p_kw = stats.kruskal(*valid).pvalue if len(valid) == len(comparison_groups) else np.nan
            for group_a, group_b in combinations(comparison_groups, 2):
                a_, b_ = values[group_a], values[group_b]
                p_mwu = stats.mannwhitneyu(a_, b_, alternative="two-sided").pvalue if len(a_) and len(b_) \
                    else np.nan
                row = {"mark": m, "line": g, "group_a": group_a, "group_b": group_b,
                       "n_a": len(a_), "n_b": len(b_), "P_kruskal_wallis": p_kw, "P_pairwise_MWU": p_mwu,
                       "P_stratified": van_elteren(a_.to_numpy(), b_.to_numpy(), comp[group_a], comp[group_b])}
                for st in ("core", "accessory"):
                    xa, xb = a_[comp[group_a] == st], b_[comp[group_b] == st]
                    row.update({f"n_a_{st}": len(xa), f"n_b_{st}": len(xb),
                                f"median_a_{st}": xa.median(), f"median_b_{st}": xb.median(),
                                f"P_{st}": stats.mannwhitneyu(xa, xb, alternative="two-sided").pvalue
                                if len(xa) and len(xb) else np.nan})
                pair_rows.append(row)
    pairwise = pd.DataFrame(pair_rows)
    pairwise["P_pairwise_MWU_BH"] = np.nan
    valid = pairwise.P_pairwise_MWU.notna()
    if valid.any():
        pvals = pairwise.loc[valid, "P_pairwise_MWU"].to_numpy()
        order = np.argsort(pvals)
        adjusted = np.minimum.accumulate((pvals[order] * len(pvals) /
                                          np.arange(1, len(pvals) + 1))[::-1])[::-1]
        qvals = np.empty_like(pvals)
        qvals[order] = np.minimum(adjusted, 1)
        pairwise.loc[valid, "P_pairwise_MWU_BH"] = qvals
    for col in ("P_stratified", "P_core", "P_accessory"):
        pairwise[col + "_BH"] = bh(pairwise[col].to_numpy())
    pairwise.to_csv(os.path.join(OUT, "IPO323_parents_chip_group_pairwise.tsv"), sep="\t",
                    index=False, float_format="%.5g")
    print(s[["group", "mark", "line", "n", "n_total", "mean", "median_dim2_minus_WT", "P_paired_wilcoxon"]]
          .round(3).to_string(index=False))
    print(f"\nk-mer mappability (% unique positions), median per group:\n"
          f"{f.groupby('group').pct_unique_kmer.median().round(1).to_string()}")
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
