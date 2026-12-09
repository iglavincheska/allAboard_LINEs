#!/usr/bin/env python3
"""LINE_07_group_robustness.py -- is the sequence-group partition of LINE_01 an artefact of its clustering settings?

Reference (the published definition; the same distance as the Fig 2 UPGMA tree)
    distance   d = 1 - identity/100 x coverage of the best blastn HSP, coverage being the HSP length over the
               length of the shorter sequence; pairs with no HSP are unrelated (d = 1)
    linkage    average (UPGMA);  cut at D_CUT = 0.05
Coverage is part of the distance, so no separate coverage mask is needed. The partition is recomputed here from
the pair table rather than read from LINE_01's labels, because LINE_01 writes every one-member cluster as
"singleton" and the agreement statistic needs them kept apart.
The cut is a product, so it does not by itself impose an identity floor; the implied floors actually realised in
the data (printed by this script) are what the methods should quote.

Checks
    Threshold            cut at the lower and the upper edge of the gap in merge heights that contains the cut,
                         so the question "would a defensible nearby cut give another answer?" is answered with
                         the data rather than with round numbers
    Linkage method       single, complete, weighted, ward (average is the reference)
    Distance definition  d = 1 - identity/100 for pairs covering >= GROUP_MIN_COV of the shorter sequence, all
                         others unrelated, cut at 1 - GROUP_IDENTITY/100 (identity and coverage kept separate)
    Alignment strategy   p-distance of one multiple sequence alignment of all insertions (LINE_06), cut at its own
                         threshold -- read from LINE_06's output if present

Agreement   fraction of insertion PAIRS whose co-clustering agrees with the reference, i.e. of all n(n-1)/2 pairs,
            the fraction that are either together in both partitions or apart in both. Every one-member cluster is
            its own cluster, so two singletons count as apart.

Input   local/out/LINEs/05.LINEs.1_pairs.tsv              all-against-all blastn pairs (qseqid, sseqid, pident, coverage)
        local/out/LINEs/05.LINEs.1_insertion_groups.tsv   LINE_01's partition (to check the reference reproduces it)
        local/out/LINEs/05.LINEs.6_msa_groups.tsv         optional, from LINE_06
Output  local/out/LINEs/05.LINEs.7_group_robustness.tsv   the table (Supplementary Note [X])
Usage   python /Users/iglavinchesk/WP2/FINAL/local/LINE_07_group_robustness.py
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT_DIR = os.path.join(LOCAL_OUT, "LINEs")
PAIRS = os.path.join(OUT_DIR, "05.LINEs.1_pairs.tsv")
REF_GROUPS = os.path.join(OUT_DIR, "05.LINEs.1_insertion_groups.tsv")
MSA_GROUPS = os.path.join(OUT_DIR, "05.LINEs.6_msa_groups.tsv")
OUT = os.path.join(OUT_DIR, "05.LINEs.7_group_robustness.tsv")
OUT_SWEEP = os.path.join(OUT_DIR, "05.LINEs.7_cut_sensitivity.tsv")

D_CUT = 0.05                  # reference: d = 1 - identity x coverage <= this
GROUP_MIN_COV = 0.8           # alternative definition: identity and coverage kept separate
GROUP_IDENTITY = 99
ALT_CUT = round(1 - GROUP_IDENTITY / 100, 10)
MSA_LABEL = "multiple sequence alignment, p-distance (LINE_06)"


# ------------------------------------------------------------------------------------------- matrices
def matrices():
    """ids, and the two distance matrices: 1 - identity x coverage (reference), and coverage-masked 1 - identity"""
    p = pd.read_csv(PAIRS, sep="\t", dtype={"qseqid": str, "sseqid": str})
    groups = pd.read_csv(REF_GROUPS, sep="\t", dtype={"id": str})
    if groups.id.isna().any() or groups.id.duplicated().any():
        raise ValueError(f"{REF_GROUPS} contains missing or duplicate insertion IDs")
    ids = sorted(groups.id)
    if not (set(p.qseqid) | set(p.sseqid)).issubset(ids):
        raise ValueError(f"{PAIRS} contains insertion IDs absent from {REF_GROUPS}")
    ix = {s: i for i, s in enumerate(ids)}
    n = len(ids)
    Didcov = np.ones((n, n))                      # reference: 1 - identity x coverage
    Dmask = np.ones((n, n))                       # alternative: 1 - identity, unrelated below the coverage mask
    for q, s, pid, cov in zip(p.qseqid, p.sseqid, p.pident, p.coverage):
        i, j = ix[q], ix[s]
        d_id = 1 - pid / 100
        Didcov[i, j] = Didcov[j, i] = min(Didcov[i, j], 1 - pid / 100 * cov)
        if cov >= GROUP_MIN_COV:
            Dmask[i, j] = Dmask[j, i] = min(Dmask[i, j], d_id)
    for D in (Didcov, Dmask):
        np.fill_diagonal(D, 0.0)
    return ids, Didcov, Dmask


def implied_floors():
    """what d <= D_CUT actually admits in this dataset. The cut is a product, so at full coverage it would admit a
    pair of only (1 - D_CUT) identity; the floors realised here are the numbers the methods should quote."""
    p = pd.read_csv(PAIRS, sep="\t")
    k = p[(1 - p.pident / 100 * p.coverage) <= D_CUT]
    if k.empty:
        return "no pair within the cut"
    return (f"{len(k)} of {len(p)} pairs are within d <= {D_CUT}; all of them have identity >= "
            f"{k.pident.min():.2f} % over >= {100 * k.coverage.min():.1f} % of the shorter sequence "
            f"(at full coverage the cut alone would admit {100 * (1 - D_CUT):.0f} % identity)")


def cluster(D, method, cut):
    Z = linkage(squareform(D, checks=False), method=method)
    return fcluster(Z, t=cut, criterion="distance"), Z


# ------------------------------------------------------------------------------------------- statistics
def describe(lab):
    s = pd.Series(lab).value_counts()
    big = s[s > 1]
    return dict(n_groups=int(len(big)), n_singletons=int((s == 1).sum()),
                largest=int(big.max()) if len(big) else 0)


def agreement(a, b):
    """fraction of pairs co-clustered consistently between two partitions"""
    a, b = np.asarray(a), np.asarray(b)
    iu = np.triu_indices(len(a), 1)
    same_a = (a[:, None] == a[None, :])[iu]
    same_b = (b[:, None] == b[None, :])[iu]
    return 100.0 * np.mean(same_a == same_b)


def gap_edges(Z, cut):
    """lower and upper edge of the gap in merge heights that contains `cut`; (nan, nan) if there is none"""
    h = np.unique(np.round(Z[:, 2], 10))
    below, above = h[h < cut], h[h > cut]
    return (float(below.max()) if len(below) else np.nan,
            float(above.min()) if len(above) else np.nan)


# ------------------------------------------------------------------------------------------- table
def row(check, setting, lab, ref):
    d = describe(lab)
    return {"Check": check, "Setting": setting, "Groups (n > 1)": d["n_groups"],
            "Singletons": d["n_singletons"], "Largest group": d["largest"],
            "Agreement (%)": round(agreement(lab, ref), 2)}


def sweep(D, Z, ref):
    """the plateau of cut values that leave the partition unchanged, and the first cut on each side that does not.

    Clusters change only at a merge height, so the plateau is bounded by the merge heights bracketing the chosen
    cut: every cut from the highest merge at or below it, up to (not including) the next merge above it, gives the
    same partition. Reporting that interval, where in it the chosen cut sits, and what the first differing cut on
    each side does, is what justifies the choice -- a sweep over round numbers only shows how far outside it the
    partition eventually breaks. Heights are used unrounded; rounding one and cutting at it can fall below the
    merge it names and silently exclude it."""
    h = np.sort(np.unique(Z[:, 2]))
    at_or_below = h[h <= D_CUT]
    lo = at_or_below.max() if len(at_or_below) else np.nan
    below = h[h < lo] if np.isfinite(lo) else np.array([])
    above = h[h > D_CUT]
    hi = above.min() if len(above) else np.nan
    plan = [(below.max() if len(below) else np.nan, "last cut below the plateau"),
            (lo, "lower bound of the plateau"),
            (D_CUT, "chosen cut"),
            (hi, "first cut above the plateau")]
    rows = []
    for t, note in plan:
        if not np.isfinite(t):
            continue
        lab, _ = cluster(D, "average", t)
        d = describe(lab)
        rows.append({"cut": float(t), "note": note, "identity_x_coverage_min": round(1 - t, 4),
                     "groups": d["n_groups"], "singletons": d["n_singletons"], "largest": d["largest"],
                     "agreement_pct": round(agreement(lab, ref), 2)})
    S = pd.DataFrame(rows)
    S["cut"] = S.cut.round(6)
    return S, float(lo), float(hi)


def main():
    if not os.path.exists(PAIRS):
        sys.exit(f"missing {PAIRS} -- run LINE_01 first")
    ids, Didcov, Dmask = matrices()
    ref, Zref = cluster(Didcov, "average", D_CUT)
    rows = [row("Reference", f"d = 1 - identity x coverage <= {D_CUT}, average linkage", ref, ref)]
    print("  " + implied_floors())

    # does the reference reproduce LINE_01's own partition?
    if os.path.exists(REF_GROUPS):
        g = pd.read_csv(REF_GROUPS, sep="\t").set_index("id").reindex(ids)
        lab01 = g.seq_group.to_numpy()
        # LINE_01 collapses every one-member cluster to "singleton": split them again before comparing
        lab01 = np.array([f"{s}_{i}" if s == "singleton" else s for i, s in zip(ids, lab01)])
        a = agreement(ref, lab01)
        print(f"  reference vs LINE_01 labels: {a:.2f} % pair agreement"
              + ("" if a == 100 else "   <-- CHECK: the reference does not reproduce LINE_01"))

    lo, hi = gap_edges(Zref, D_CUT)
    for edge, t in (("lower", lo), ("upper", hi)):
        if np.isfinite(t):
            lab, _ = cluster(Didcov, "average", t)
            rows.append(row("Threshold", f"cut at the {edge} edge of the gap ({t:.4f})", lab, ref))

    for m in ("single", "complete", "weighted", "ward"):
        lab, _ = cluster(Didcov, m, D_CUT)
        rows.append(row("Linkage method", m, lab, ref))

    lab, _ = cluster(Dmask, "average", ALT_CUT)
    rows.append(row("Distance definition", f"d = 1 - identity, pairs < {GROUP_MIN_COV:.0%} coverage unrelated, "
                                           f"cut {ALT_CUT} (identity >= {GROUP_IDENTITY} %)", lab, ref))

    if os.path.exists(MSA_GROUPS):
        m = pd.read_csv(MSA_GROUPS, sep="\t").set_index("id").reindex(ids)
        if m.msa_cluster.isna().any():
            print("  LINE_06 output does not cover every insertion -> MSA row skipped")
        else:
            rows.append(row("Alignment strategy", MSA_LABEL, m.msa_cluster.to_numpy(), ref))
    else:
        print(f"  {MSA_GROUPS} not found -> MSA row skipped (run LINE_06 first)")

    S, lo, hi = sweep(Didcov, Zref, ref)
    S.to_csv(OUT_SWEEP, sep="\t", index=False)
    print(f"  plateau -> {OUT_SWEEP}: the partition is identical for every cut in [{lo:.4f}, {hi:.4f}), "
          f"which contains the chosen {D_CUT}")
    print(S.to_string(index=False))
    T = pd.DataFrame(rows)
    T.to_csv(OUT, sep="\t", index=False)
    print(T.to_string(index=False))
    print(f"  -> {OUT}")


if __name__ == "__main__":
    main()
