"""Logistic growth fit shared by PHENO_00 (ancestors, Dec 2023 assay) and PHENO_01 (evolved lines vs parents, batch B5).

Model     N(t) = K / (1 + ((K - N0) / N0) exp(-r t)), N0 fixed at the inoculum (2.5 x 10^5 spores / mL = Y0, in 10^6).
Data      median spore density over the wells per time point (10^6 / mL), t = 0 set to N0, cut at the peak (rising
          phase only; a logistic model cannot describe a post-peak decline).
Fit       least squares on log(K), log(r) from a grid of starts (K = 1.01-10 x the highest density, r = 0.02-0.5 h^-1),
          bounds K in (1.001 N0, K_UPPER), r in (1e-5, 10); best = lowest SSR.
Reliable  K < 0.95 K_UPPER and K <= 5 x the highest observed density; otherwise K and r are not reported (no plateau).
Derived   doubling time = ln 2 / r; time to a fraction q of K: t_q = ln(q / (1 - q) x (K - N0) / N0) / r.
"""
import numpy as np
from scipy.optimize import least_squares

Y0 = 0.25            # 10^6 spores / mL (inoculum)
K_UPPER = 1e4        # 10^6 spores / mL


def logistic(K, r, t, n0=Y0):
    return K / (1 + ((K - n0) / n0) * np.exp(-r * np.asarray(t, float)))


def t_fraction(K, r, q, n0=Y0):
    """time (h) at which the logistic curve reaches q x K"""
    return np.log(q / (1 - q) * (K - n0) / n0) / r


def fit_median(median, n0=Y0):
    """median: pandas Series density (10^6 / mL) indexed by time (h), t > 0. Returns a dict of the fit."""
    med = median.dropna()
    if med.empty:
        raise ValueError("no growth measurements")
    med = med.iloc[: int(np.argmax(med.to_numpy())) + 1]                     # rising phase up to the peak
    t = np.r_[0.0, med.index.to_numpy(float)]
    y = np.r_[n0, med.to_numpy(float)]
    fits = []
    for km in (1.01, 1.3, 2, 4, 10):
        for r0 in (0.02, 0.05, 0.1, 0.2, 0.5):
            f = least_squares(lambda p: logistic(*np.exp(p), t, n0) - y, np.log([max(y) * km, r0]),
                              bounds=(np.log([n0 * 1.001, 1e-5]), np.log([K_UPPER, 10.0])), max_nfev=20000)
            if f.success:
                fits.append(f)
    if not fits:
        raise RuntimeError("all fits failed")
    best = min(fits, key=lambda f: np.sum(f.fun ** 2))
    K, r = np.exp(best.x)
    sst = np.sum((y - y.mean()) ** 2)
    ok = bool(K < 0.95 * K_UPPER and K <= 5 * max(y))
    return dict(n_timepoints=len(med), last_hpi=float(med.index[-1]), max_observed_million_per_ml=float(max(y)),
                K_million_per_ml=K if ok else np.nan, r_per_h=r if ok else np.nan,
                doubling_time_h=np.log(2) / r if ok else np.nan,
                fit_R2=1 - np.sum(best.fun ** 2) / sst if sst else np.nan, fit_reliable=ok,
                fit_note="" if ok else "no clear plateau; K and doubling time not estimated")
