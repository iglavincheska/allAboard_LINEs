"""Matching rule of the matched other-TE set (CHIP_00c_matched_otherTEs.py: one main set, plus MATCH_DRAWS
replicate sets for the pooled confidence intervals): one other-TE copy per passenger copy, without replacement, from the same core / accessory compartment,
of similar length and with a similar TE content of its flanks (fraction of TE bp in FLANK_FROM-FLANK_TO bp on both
sides; nested / TE-embedded copies are then matched by TE-embedded copies). Tolerances are widened step by step
(STEPS) when no candidate is left."""
import numpy as np

ACCESSORY_FROM = 14
FLANK_FROM, FLANK_TO = 250, 2500
STEPS = [((0.8, 1.25), 0.10), ((0.5, 2.0), 0.10), ((0.5, 2.0), 0.20), ((0.33, 3.0), 0.30)]   # (length ratio, |dTE|)
MATCH_SEED = 1


def compartment(chrom_series):
    return np.where(chrom_series.str.extract(r"^(\d+)")[0].astype(float) >= ACCESSORY_FROM, "accessory", "core")


def flank_te_fraction(t, all_te):
    """fraction of TE bp in the flanks of every copy in t; all_te: chrom / start (1-based) / end of all TE copies."""
    masks = {}
    for c, d in all_te.groupby("chrom"):
        m = np.zeros(int(d.end.max()) + FLANK_TO + 10, bool)
        for a, b in zip(d.start.to_numpy() - 1, d.end.to_numpy()):
            m[a:b] = True
        masks[c] = m
    out = []
    for c, s, e in zip(t.chrom, t.start.to_numpy() - 1, t.end.to_numpy()):
        m = masks.get(c)
        if m is None:
            out.append(np.nan)
            continue
        parts = [m[max(s - FLANK_TO, 0):max(s - FLANK_FROM, 0)], m[min(e + FLANK_FROM, len(m)):min(e + FLANK_TO, len(m))]]
        n = sum(len(p) for p in parts)
        out.append(sum(p.sum() for p in parts) / n if n else np.nan)
    return np.array(out)


def match_pairs(cases, pool, seed=MATCH_SEED):
    """cases / pool: DataFrames with compartment, length, flank_te; returns {case index label: pool index label} (one
    pool copy per case where possible), cases taken in the order of a seeded random permutation."""
    rng = np.random.default_rng(seed)
    used = set()
    pairs = {}                          # case index label -> pool index label
    pc, pl, pf = pool.compartment.to_numpy(), pool.length.to_numpy(), pool.flank_te.to_numpy()
    idx = pool.index.to_numpy()
    free = np.ones(len(pool), bool)
    n_step = [0] * len(STEPS)
    n_unmatched = 0
    n_eligible = []                     # candidates available at the step used, per case: how constrained the draw was
    achieved = []                       # (length ratio, |dTE|) actually achieved, for the matching diagnostics
    for i in rng.permutation(cases.index.to_numpy()):
        r = cases.loc[i]
        hit = False
        for k, ((lo, hi), dte) in enumerate(STEPS):
            ok = free & (pc == r.compartment) & (pl >= lo * r.length) & (pl <= hi * r.length)
            if np.isfinite(r.flank_te):
                ok &= np.abs(pf - r.flank_te) <= dte
            if ok.any():
                n_eligible.append(int(ok.sum()))
                j = rng.choice(np.flatnonzero(ok))
                free[j] = False
                used.add(idx[j])
                pairs[i] = idx[j]
                n_step[k] += 1
                achieved.append((pl[j] / r.length if r.length else np.nan,
                                 abs(pf[j] - r.flank_te) if np.isfinite(r.flank_te) else np.nan))
                hit = True
                break
        if not hit:
            n_unmatched += 1
    tot = sum(n_step)
    print("    matching: " + "; ".join(
        f"step {k + 1} (len {lo}-{hi}, |dTE| <= {dte}) {n}" + (f" ({100 * n / tot:.0f}%)" if tot else "")
        for k, (((lo, hi), dte), n) in enumerate(zip(STEPS, n_step)))
          + f"; unmatched {n_unmatched}")
    if n_eligible:
        e = np.array(n_eligible)
        print(f"    eligible candidates per case: median {np.median(e):.0f}, min {e.min()}, max {e.max()}, "
              f"{100 * np.mean(e == 1):.0f} % with a single candidate "
              f"(the draw is only reproducible-by-seed where this is > 1)")
    if achieved:
        a = np.array(achieved, float)
        with np.errstate(invalid="ignore"):
            print(f"    achieved: length ratio median {np.nanmedian(a[:, 0]):.2f} "
                  f"(90th pct of |log2| {np.nanpercentile(np.abs(np.log2(a[:, 0])), 90):.2f}); "
                  f"|dTE| median {np.nanmedian(a[:, 1]):.3f}, max {np.nanmax(a[:, 1]):.3f}")
    return pairs


def match(cases, pool, seed=MATCH_SEED):
    """pool index labels chosen (one per case where possible); see match_pairs."""
    return sorted(match_pairs(cases, pool, seed).values())
