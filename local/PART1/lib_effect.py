"""Effect sizes for paired methylation differences (shared by 5mC_01 / 5mC_03).

  cohen_dz(d)              mean(d) / sd(d): standardised paired effect (dz; |dz| ~0.2 small, 0.5 medium, 0.8 large)
  rank_biserial(d)         matched-pairs rank-biserial r for the Wilcoxon signed-rank test, in [-1, 1]:
                           (sum of ranks of positive d - sum of ranks of negative d) / total rank sum; zeros dropped
  block_bootstrap_ci(...)  95% CI of mean(d) resampling genomic blocks (chrom x BLOCK_BP windows) instead of single
                           features, so neighbouring features move together; wider and more honest than the
                           per-feature bootstrap when features are spatially autocorrelated
  t_ci(d)                  95% t-based CI of mean(d) (for the strain-level test, n = 4)
"""
import numpy as np
from scipy.stats import rankdata, t as t_dist

BLOCK_BP = 100_000
N_BOOT, RNG_SEED = 2000, 0


def cohen_dz(d):
    d = np.asarray(d, float)
    if len(d) < 2 or d.std(ddof=1) == 0:
        return np.nan
    return d.mean() / d.std(ddof=1)


def rank_biserial(d):
    d = np.asarray(d, float)
    d = d[d != 0]
    if len(d) == 0:
        return np.nan
    r = rankdata(np.abs(d))
    return (r[d > 0].sum() - r[d < 0].sum()) / r.sum()


def block_bootstrap_ci(d, chrom, start, block_bp=BLOCK_BP, n_boot=N_BOOT, seed=RNG_SEED):
    """Returns (ci_lo, ci_hi, n_blocks)."""
    d = np.asarray(d, float)
    if len(d) < 2:
        return np.nan, np.nan, 0
    keys = np.char.add(np.asarray(chrom, str), np.char.add(":", (np.asarray(start) // block_bp).astype(str)))
    _, inv = np.unique(keys, return_inverse=True)
    sums = np.bincount(inv, weights=d)
    cnts = np.bincount(inv).astype(float)
    nb = len(sums)
    if nb < 2:
        return np.nan, np.nan, nb
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, nb, size=(n_boot, nb))
    means = sums[idx].sum(axis=1) / cnts[idx].sum(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return lo, hi, nb


def t_ci(d, level=0.95):
    d = np.asarray(d, float)
    n = len(d)
    if n < 2:
        return np.nan, np.nan
    half = t_dist.ppf(0.5 + level / 2, n - 1) * d.std(ddof=1) / np.sqrt(n)
    return d.mean() - half, d.mean() + half