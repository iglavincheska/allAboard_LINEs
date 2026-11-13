#!/usr/bin/env python3
"""Parents: summary statistics for the text and Supplementary Table 1 (no new bigwig reading).

Reads the outputs of 5mC_01 / 5mC_02 in local/out and writes two small tables:
  5mC_parent_TE_copy_summary.tsv   per strain, paired TE copies (Earl Grey, >= MIN_CPG CpGs in both genotypes):
                                   n, mean methylation WT / mutant, mean delta (mutant - WT) with 95% bootstrap CI,
                                   % copies > 50% methylated in WT / mutant, paired Wilcoxon signed-rank p;
                                   and a 100 kb block-bootstrap CI of the mean delta (delta_blockci_lo/hi) that 
                                   allows for spatial autocorrelation (over copies; n = 1 parent per genotype, 
                                   so p only says the two genomes differ)
  5mC_parent_context_share.tsv     per strain x context (CDS / TE / intergenic, paired features): % of bp, % of CpG
                                   sites, mean methylation and % of the total methylation signal (sum over CpGs) in
                                   the genotype with functional dim2 (+dim2) and without (-dim2)
Run: python 5mC_03_parent_summary_tables.py
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import lib5mc as L
import lib_effect as E

HIGH_METH = 50.0
N_BOOT, RNG_SEED = 2000, 0
IN_COPY = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_per_copy.tsv")
IN_FEAT = os.path.join(L.LOCAL_OUT, "5mC_parent_context_per_feature.tsv.gz")
OUT_TE = os.path.join(L.LOCAL_OUT, "5mC_parent_TE_copy_summary.tsv")
OUT_SHARE = os.path.join(L.LOCAL_OUT, "5mC_parent_context_share.tsv")


def boot_ci(x):
    rng = np.random.default_rng(RNG_SEED)
    b = x[rng.integers(0, len(x), size=(N_BOOT, len(x)))].mean(axis=1)
    return np.percentile(b, [2.5, 97.5])


def main():
    t = pd.read_csv(IN_COPY, sep="\t")
    t = t[t.paired.astype(bool)]
    rows = []
    for s in L.STRAIN_ORDER:
        g = t[t.strain == s]
        d = g.delta_mut_wt.to_numpy(float)
        lo, hi = boot_ci(d)
        blo, bhi, nb = E.block_bootstrap_ci(d, g.chrom.to_numpy(), g.start.to_numpy())
        rows.append({"strain": s, "wt_status": L.WT_DIM2_STATUS[s], "n_copies": len(g),
                     "mean_wt": g.meth_wt.mean(), "mean_mut": g.meth_mut.mean(),
                     "delta_mean": d.mean(), "delta_ci_lo": lo, "delta_ci_hi": hi,
                     "delta_blockci_lo": blo, "delta_blockci_hi": bhi, "n_blocks": nb,
                     "cohen_dz": E.cohen_dz(d), "rank_biserial": E.rank_biserial(d),
                     "pct_above50_wt": 100 * (g.meth_wt > HIGH_METH).mean(),
                     "pct_above50_mut": 100 * (g.meth_mut > HIGH_METH).mean(),
                     "wilcoxon_p": wilcoxon(g.meth_mut, g.meth_wt).pvalue})
    te = pd.DataFrame(rows)
    te.to_csv(OUT_TE, sep="\t", index=False)

    f = pd.read_csv(IN_FEAT, sep="\t").dropna(subset=["delta"])
    rows = []
    for s in L.STRAIN_ORDER:
        g = f[f.strain == s]
        for status, m, n in (("+dim2", "meth_plus", "n_cpg_plus"), ("-dim2", "meth_minus", "n_cpg_minus")):
            sig = g[m] * g[n]
            for ctx in ["CDS", "TE", "intergenic"]:
                k = g.context == ctx
                rows.append({"strain": s, "genotype": status, "context": ctx,
                             "pct_bp": 100 * g.len_bp[k].sum() / g.len_bp.sum(),
                             "pct_cpg": 100 * g[n][k].sum() / g[n].sum(),
                             "mean_meth": g[m][k].mean(),
                             "pct_meth_signal": 100 * sig[k].sum() / sig.sum()})
    share = pd.DataFrame(rows)
    share.to_csv(OUT_SHARE, sep="\t", index=False)
    with pd.option_context("display.width", 200):
        print(te.round(3).to_string(index=False))
        print(share[share.genotype == "+dim2"].round(1).to_string(index=False))
    print(f"Wrote {OUT_TE}\nWrote {OUT_SHARE}")


if __name__ == "__main__":
    main()