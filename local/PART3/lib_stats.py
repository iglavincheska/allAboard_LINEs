"""Statistics shared by the PART3 scripts (one implementation each): BH adjustment, van Elteren test (Wilcoxon
rank-sum stratified by core / accessory compartment), bootstrap CI of the median, paired Wilcoxon."""
import numpy as np
from scipy import stats

N_BOOT = 2000            # bootstrap resamples (median CI)
BOOT_SEED = 1


def bh(p):
    """Benjamini-Hochberg adjusted P; NaN stays NaN and is not counted."""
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


def median_ci(v, rng, n_boot=N_BOOT):
    """percentile bootstrap 95 % CI of the median."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) < 2:
        return np.nan, np.nan
    b = np.median(rng.choice(v, (n_boot, len(v)), replace=True), axis=1)
    return tuple(np.percentile(b, [2.5, 97.5]))


def van_elteren(a, b, sa, sb):
    """stratified Wilcoxon rank-sum (van Elteren, weights 1 / (n_stratum + 1)): values a, b with strata labels sa, sb
    -> two-sided P."""
    a, b, sa, sb = (np.asarray(x) for x in (a, b, sa, sb))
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


def mwu(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    return stats.mannwhitneyu(a, b, alternative="two-sided").pvalue if len(a) and len(b) else np.nan


def paired_wilcoxon(x, y):
    """two-sided paired Wilcoxon on the pairs where both are finite -> (n pairs, median of y - x, P)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    d = y[ok] - x[ok]
    p = stats.wilcoxon(y[ok], x[ok]).pvalue if ok.sum() > 1 and (d != 0).any() else np.nan
    return int(ok.sum()), (float(np.median(d)) if len(d) else np.nan), p
