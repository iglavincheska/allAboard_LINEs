#!/usr/bin/env python3
"""Parents: Dim2-dependent CpG methylation change per genomic context (CDS / TE / intergenic).

Feeds Supplementary Fig. 1a, inputs from the HPC v2 run.
  Contexts (mutually exclusive): CDS (genesLifted.gff, merged) > TE (filteredRepeats.bed minus CDS) > intergenic (rest).
  Per feature: mean over CpG sites with data; dropped if < MIN_CPG sites in either genotype (paired).
  delta = (+dim2) - (-dim2) (Dim2 direction); delta_mut_wt = mutant - WT (= delta in IPO323/3D7, -delta in
  IR0126B/IR0148B, where the WT carries the functional dim2).
  Summary: mean delta_mut_wt per strain x context (+ "overall" = all features of the three contexts pooled, i.e. the
  whole nuclear genome) with a 95% bootstrap CI over features and a paired Wilcoxon signed-rank test (WT vs mutant
  per feature). n = 1 parent per genotype, so CI and p are over features, not biological replicates.
Outputs (local/out):
  5mC_parent_context_per_feature.tsv.gz   every feature (paired or not), methylation per genotype, delta
  5mC_parent_context_summary.tsv       per strain x context (+ overall): n, means, delta mean + bootstrap CI, median, Wilcoxon p;
                                       effect sizes: cohen_dz, rank_biserial (Wilcoxon r), and a block-bootstrap CI
                                       (100 kb genomic blocks, delta_blockci_lo/hi, n_blocks) that allows for spatial
                                       autocorrelation -- report this CI rather than the per-feature one
  5mC_parent_genomewide_perCpG.tsv     per strain x genotype: mean / median CpG methylation over all nuclear CpG sites,
                                       % CpGs > 50%  (genome-wide level, per CpG); te_mean_meth / te_n_cpg = the
                                       same over CpGs inside TE loci (BED minus CDS, merged)
  5mC_parent_genomewide_test.tsv       +dim2 vs -dim2 genome-wide and TE-loci means, paired t-test (4 strains = replicates),
                                       with mean delta, 95% t CI of the delta, and cohen_dz across strains
Run: python 5mC_01_parent_contexts.py
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, ttest_rel
import lib5mc as L
import lib_effect as E

CONTEXTS = ["CDS", "TE", "intergenic"]
N_BOOT, RNG_SEED = 2000, 0
OUT_FEAT = os.path.join(L.LOCAL_OUT, "5mC_parent_context_per_feature.tsv.gz")
OUT_SUM = os.path.join(L.LOCAL_OUT, "5mC_parent_context_summary.tsv")
OUT_GW = os.path.join(L.LOCAL_OUT, "5mC_parent_genomewide_perCpG.tsv")
OUT_GW_TEST = os.path.join(L.LOCAL_OUT, "5mC_parent_genomewide_test.tsv")
HIGH_METH = 50.0     # "highly methylated" CpG: score > this (%)


def parse_bed(path):
    iv = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            iv.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""))
        #print(iv)
    return iv


def build_features(strain, chrom_lengths):
    """List of (context, chrom, start, end, name, pieces)."""
    cds = L.parse_gff_cds(L.annot(strain, "cds_gff"))
    tes = parse_bed(L.annot(strain, "te_bed"))
    feats = []
    for chrom, clen in chrom_lengths.items():
        cds_ivs = L.merge_intervals(cds.get(chrom, []))
        cds_starts = [s for s, _ in cds_ivs]
        feats += [("CDS", chrom, s, e, "", [(s, e)]) for s, e in cds_ivs]
        te_list = tes.get(chrom, [])
        for s, e, name in te_list:
            pieces = L.remove_cds((s, e), cds_ivs, cds_starts)
            if pieces:
                feats.append(("TE", chrom, s, e, name, pieces))
        occupied = L.merge_intervals(cds_ivs + [(s, e) for s, e, _ in te_list])
        prev = 0
        for s, e in occupied + [(clen, clen)]:
            if s > prev:
                feats.append(("intergenic", chrom, prev, s, "", [(prev, s)]))
            prev = max(prev, e)
    return feats


def bootstrap_ci(x, n_boot=N_BOOT, seed=RNG_SEED, chunk=200):
    n = len(x)
    if n < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    boots = [x[rng.integers(0, n, size=(min(chunk, n_boot - s), n))].mean(axis=1) for s in range(0, n_boot, chunk)]
    return tuple(np.percentile(np.concatenate(boots), [2.5, 97.5]))


def main():
    os.makedirs(L.LOCAL_OUT, exist_ok=True)
    tables, gw = [], []
    for strain in L.STRAIN_ORDER:
        arr_m, arr_p, lengths = L.load_pair(strain)
        print(arr_m)
        # genome-wide level: mean over all nuclear CpG sites with data (per CpG, not per feature), per genotype
        for status, arr in (("-dim2", arr_m), ("+dim2", arr_p)):
            v = np.concatenate([np.diff(cum) for _, cum in arr.values()])
            gw.append({"strain": strain, "genotype": status,
                       "role": "WT" if L.WT_DIM2_STATUS[strain] == status else "mutant",
                       "n_cpg": len(v), "mean_meth": v.mean(), "median_meth": np.median(v),
                       "pct_cpg_above_50": 100 * (v > HIGH_METH).mean()}) # PCT CPG >50 is legacy, don't use in final version
        feats = build_features(strain, lengths)
        # TE loci level: mean over all CpG sites inside TE pieces (BED minus CDS, merged so no CpG counts twice)
        te_iv = {}
        for f in feats:
            if f[0] == "TE":
                te_iv.setdefault(f[1], []).extend(f[5])
        te_iv = {c: L.merge_intervals(v) for c, v in te_iv.items()}
        for row, arr in zip(gw[-2:], (arr_m, arr_p)):
            ssum, n = 0.0, 0
            for c, ivs in te_iv.items():
                if c not in arr or not ivs:
                    continue
                starts, cum = arr[c]
                ps = np.array([a for a, _ in ivs]); pe = np.array([b for _, b in ivs])
                lo, hi = np.searchsorted(starts, ps), np.searchsorted(starts, pe)
                ssum += (cum[hi] - cum[lo]).sum(); n += int((hi - lo).sum())
            row["te_n_cpg"], row["te_mean_meth"] = n, ssum / n
        groups = L.piece_groups([f[5] for f in feats], [f[1] for f in feats])
        m_minus, n_minus = L.feature_means(arr_m, groups, len(feats))
        m_plus, n_plus = L.feature_means(arr_p, groups, len(feats))
        ft = pd.DataFrame({"strain": strain, "context": [f[0] for f in feats], "chrom": [f[1] for f in feats],
                           "start": [f[2] for f in feats], "end": [f[3] for f in feats], "name": [f[4] for f in feats],
                           "len_bp": [sum(e - s for s, e in f[5]) for f in feats],
                           "n_cpg_minus": n_minus, "n_cpg_plus": n_plus, "meth_minus": m_minus, "meth_plus": m_plus})
        ft["delta"] = ft.meth_plus - ft.meth_minus
        wt_minus = L.WT_DIM2_STATUS[strain] == "-dim2"
        ft["meth_wt"] = ft.meth_minus if wt_minus else ft.meth_plus
        ft["meth_mut"] = ft.meth_plus if wt_minus else ft.meth_minus
        ft["delta_mut_wt"] = ft.meth_mut - ft.meth_wt
        tables.append(ft)
        print(strain, {c: f"{int(ft[ft.context == c].delta.notna().sum())}/{int((ft.context == c).sum())} paired"
                       for c in CONTEXTS})
    gw = pd.DataFrame(gw)
    gw.to_csv(OUT_GW, sep="\t", index=False)
    trows = []
    for col, what in (("mean_meth", "genome-wide"), ("te_mean_meth", "TE loci")):
        w = gw.pivot(index="strain", columns="genotype", values=col).reindex(L.STRAIN_ORDER)
        tt = ttest_rel(w["+dim2"], w["-dim2"])
        d = w["+dim2"] - w["-dim2"]
        lo, hi = E.t_ci(d)
        trows.append({"comparison": f"{what} mean CpG methylation, +dim2 vs -dim2", "unit": "strain (n = 4)",
                      "test": "paired t-test (two-sided)", "mean_minus": w["-dim2"].mean(), "mean_plus": w["+dim2"].mean(),
                      "mean_delta": d.mean(), "delta_ci_lo": lo, "delta_ci_hi": hi,
                      "cohen_dz": E.cohen_dz(d), "min_delta": d.min(), "max_delta": d.max(), "t": tt.statistic,
                      "df": len(d) - 1, "p_value": tt.pvalue})
        print(f"{what}: paired t-test across strains: t = {tt.statistic:.2f}, p = {tt.pvalue:.3g}")
    pd.DataFrame(trows).to_csv(OUT_GW_TEST, sep="\t", index=False)
    print(gw.round(2).to_string(index=False))
    feat = pd.concat(tables, ignore_index=True)
    feat.to_csv(OUT_FEAT, sep="\t", index=False)

    rows = []
    for strain in L.STRAIN_ORDER:
        for ctx in CONTEXTS + ["overall"]:
            sel = feat.strain == strain
            if ctx != "overall":
                sel &= feat.context == ctx
            p = feat[sel].dropna(subset=["delta"])
            d = p.delta_mut_wt.to_numpy(float)
            lo, hi = bootstrap_ci(d)
            blo, bhi, nb = E.block_bootstrap_ci(d, p.chrom.to_numpy(), p.start.to_numpy())
            rows.append({"strain": strain, "wt_status": L.WT_DIM2_STATUS[strain], "context": ctx, "n_paired": len(d),
                         "mean_wt": p.meth_wt.mean(), "mean_mut": p.meth_mut.mean(),
                         "delta_mean": d.mean() if len(d) else np.nan, "delta_ci_lo": lo, "delta_ci_hi": hi,
                         "delta_median": np.median(d) if len(d) else np.nan,
                         "delta_blockci_lo": blo, "delta_blockci_hi": bhi, "n_blocks": nb,
                         "cohen_dz": E.cohen_dz(d), "rank_biserial": E.rank_biserial(d),
                         "n_up": int((d > 0).sum()), "n_down": int((d < 0).sum()),
                         "wilcoxon_p": wilcoxon(d).pvalue if len(d) else np.nan})
    summ = pd.DataFrame(rows)
    summ.to_csv(OUT_SUM, sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.precision", 2):
        print(summ)
    print(f"Wrote {OUT_FEAT}\nWrote {OUT_SUM}\nWrote {OUT_GW}\nWrote {OUT_GW_TEST}")


if __name__ == "__main__":
    main()