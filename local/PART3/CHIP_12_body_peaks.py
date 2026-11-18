"""Peak coverage of the TE bodies in the four IPO323 lines (Supp Fig 10b): is the copy marked in that line?

Copies, groups and per-line coordinates = CHIP_06 IPO323_lines_body_per_copy.tsv (new insertions only in WT R3 SC2,
on its own assembly; old passengers split by RNA_03; matched other TEs per assembly). Peaks = consensus peaks (>= 2 / 3
replicates, MACS2, unique reads) of each line and mark: WT R3 SC2 from 2own/6_peaksets (its own assembly), the other
lines from 2wtParent/6_peaksets (WT parent assembly), matching the coordinates of CHIP_06.
Per copy: % of the body bp inside a consensus peak (pct_), and % of the mappable body bp (unique input coverage >=
MIN_INPUT_COV; pctmap_, the default in Supp Fig 10b) - unmappable bp cannot carry a peak (no reads in ChIP or input). Per line and mark, all pairs of groups: Mann-Whitney U and van
Elteren (stratified by core / accessory), BH within line x mark (-> compact letters).
NB peaks are called on uniquely mapped reads: copies of low mappability (new insertions ~16-19 % unique, Supp Fig 11a /
10a) are under-called, so their coverage is a lower bound.
Outputs  local/out/CHIP/IPO323_lines_body_peaks_per_copy.tsv   copy, group, line, compartment, pct_<mark>
         local/out/CHIP/IPO323_lines_body_peaks_groups.tsv     line, group, mark, n, mean, se, median, frac_any
         local/out/CHIP/IPO323_lines_body_marked.tsv           % of copies marked (>= MARKED_PCT % of the mappable
                                                                body in peaks), Wilson 95 % CI; *_marked_pairwise.tsv:
                                                                groups within each line, Fisher's exact, BH
         local/out/CHIP/IPO323_lines_body_peaks_pairwise.tsv   mark, line, group_a, group_b, P_pairwise_MWU(_BH),
                                                                P_stratified(_BH)
Run (after CHIP_06):  python CHIP_12_body_peaks.py
"""
import os
from itertools import combinations
import numpy as np
import pandas as pd
import pyBigWig
from scipy import stats
from CHIP_02_parent_chromatin import bh, van_elteren
import lib_liftover

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
BODY = os.path.join(OUT, "IPO323_lines_body_per_copy.tsv")
PEAKS_UNIQUE = {"2wtParent": f"{WP2}/data/08_ChIPseq/FINAL/2wtParent/6_peaksets",
         "2own": f"{WP2}/data/08_ChIPseq/FINAL/2own/6_peaksets"}
PEAK_MODE = "mixed"         # "2own": every line's peaks on its own assembly (copies lifted from the WT parent assembly
                            # for the +dim2 lines with PAF; WT R3 SC2 coordinates from CHIP_06); "mixed": as CHIP_06
                            # (+dim2 lines on the WT parent assembly)
PEAKS = dict(PEAKS_UNIQUE)
LINE_MODE = {"IPO323_WT_parent": "2wtParent", "IPO323_WT_18C_R3_SC2": "2own",
             "IPO323_dim2_parent": "2own" if PEAK_MODE == "2own" else "2wtParent",
             "IPO323_dim2_18C_R2_SC1": "2own" if PEAK_MODE == "2own" else "2wtParent"}
PAFS = {"IPO323_dim2_parent": os.path.join(OUT, "IPO323_WT_parent_to_dim2_parent.paf"),
        "IPO323_dim2_18C_R2_SC1": os.path.join(OUT, "IPO323_WT_parent_to_dim2_SC1.paf")}
BW = {"2wtParent": f"{WP2}/data/08_ChIPseq/FINAL/2wtParent/4_bigwig", "2own": f"{WP2}/data/08_ChIPseq/FINAL/2own/4_bigwig"}
MIN_INPUT_COV = 0.25        # mappable bp = unique input coverage >= this (as the bigwig masks of CHIP_04 / CHIP_06)
MIN_MAPPABLE_BP = 200       # pctmap_ is NaN for copies with fewer mappable bp
LEN_RATIO = (0.8, 1.25)
N_PERM = 10000              # permutation test of the difference in mean coverage (matches the bars of Supp Fig 10b)
PERM_SEED = 1
MARKED_PCT = 50             # a copy is "marked" if >= this % of its mappable body bp is in consensus peaks
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
GROUPS = ["new insertion", "passenger: expressed, no 5mC gain", "passenger: expressed, 5mC gain",
          "passenger: not expressed", "other TEs"]


def coverage(c, peaks, inp):
    """per copy (start 1-based, end inclusive): % of all body bp inside merged peaks, and % of the mappable body bp
    (unique input >= MIN_INPUT_COV) inside peaks (NaN below MIN_MAPPABLE_BP mappable bp); and the mappable bp."""
    a_all, a_map, n_map = (np.full(len(c), np.nan) for _ in range(3))
    chroms = inp.chroms()
    for k in range(len(c)):
        ch = c.at[k, "chrom"]
        if not isinstance(ch, str) or ch not in chroms or not np.isfinite(c.at[k, "start"]):
            continue
        s0, e0 = int(c.at[k, "start"]) - 1, int(c.at[k, "end"])
        L = e0 - s0
        if L <= 0:
            continue
        inpk = np.zeros(L, bool)
        P = peaks.get(ch)
        if P is not None:
            for a, b in P[(P[:, 1] > s0) & (P[:, 0] < e0)]:
                inpk[max(a, s0) - s0:min(b, e0) - s0] = True
        mp = np.nan_to_num(np.array(inp.values(ch, s0, e0), float)) >= MIN_INPUT_COV
        a_all[k] = 100 * inpk.mean()
        n_map[k] = mp.sum()
        if mp.sum() >= MIN_MAPPABLE_BP:
            a_map[k] = 100 * inpk[mp].mean()
    return a_all, a_map, n_map


def lift_copies(c, paf):
    lf = lib_liftover.Lift(paf)
    out = []
    for ch, s1, e1 in zip(c.chrom, c.start, c.end):
        c1, a = lf.point(ch, int(s1) - 1)
        c2, b = lf.point(ch, int(e1) - 1)
        if c1 is not None and c1 == c2 and LEN_RATIO[0] <= (b + 1 - a) / (e1 - s1 + 1) <= LEN_RATIO[1]:
            out.append((c1, a + 1, b + 1))
        else:
            out.append((None, np.nan, np.nan))
    c = c.copy()
    c["chrom"], c["start"], c["end"] = [o[0] for o in out], [o[1] for o in out], [o[2] for o in out]
    print(f"  lifted {c.chrom.notna().sum()} / {len(c)} copies with {os.path.basename(paf)}")
    return c


def perm_mean_test(a, b, sa, sb, rng, n=N_PERM):
    """two-sided permutation P for the difference in means (a - b); labels shuffled within strata (core /
    accessory), so a difference in compartment composition cannot create the difference."""
    x = np.concatenate([a, b])
    st = np.concatenate([sa, sb])
    isa = np.r_[np.ones(len(a), bool), np.zeros(len(b), bool)]
    obs = a.mean() - b.mean()
    lab = np.tile(isa, (n, 1))
    for v in np.unique(st):
        k = np.flatnonzero(st == v)
        lab[:, k] = rng.permuted(lab[:, k], axis=1)
    d = (lab * x).sum(1) / len(a) - (~lab * x).sum(1) / len(b)
    return obs, (np.sum(np.abs(d) >= abs(obs) - 1e-12) + 1) / (n + 1)


def load_peaks(f):
    pk = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    res = {}
    for ch, d in pk.groupby("chrom"):
        iv = d.sort_values("start")[["start", "end"]].to_numpy()
        merged = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        res[ch] = np.array(merged)
    return res


def main(reads="unique"):
    """reads: "unique" (peaks 6_peaksets, mappable = unique input) or "all" (peaks from all reads incl. multimappers,
    08b/09b_*_all.sh -> 6_peaksets_all, mappable = all-read input); outputs get the suffix "" / "_allreads"."""
    global PEAKS
    suf = "" if reads == "unique" else "_allreads"
    if reads == "all":
        PEAKS = {k: v + "_all" for k, v in PEAKS_UNIQUE.items()}
    else:
        PEAKS = dict(PEAKS_UNIQUE)
    print(f"reads: {reads}")
    b = pd.read_csv(BODY, sep="\t")
    rows = []
    for ln, mode in LINE_MODE.items():
        c = b[b.line == ln][["copy", "copy_id", "group", "line", "compartment", "chrom", "start", "end"]] \
            .reset_index(drop=True)
        if mode == "2own" and ln in PAFS:                    # +dim2 lines on their own assemblies
            if not os.path.exists(PAFS[ln]):
                print(f"  WARNING: {PAFS[ln]} not found - {ln} left out (make the PAF with minimap2)")
                continue
            c = lift_copies(c, PAFS[ln])
        inp = pyBigWig.open(f"{BW[mode]}/{ln}_input.{reads}.1x.bw")
        for m in MARKS:
            f = f"{PEAKS[mode]}/{m}_{ln}.consensus_min2.bed"
            if not os.path.exists(f):
                print(f"  WARNING: {f} not found")
                c[f"pct_{m}"] = c[f"pctmap_{m}"] = np.nan
                continue
            c[f"pct_{m}"], c[f"pctmap_{m}"], c["mappable_bp"] = coverage(c, load_peaks(f), inp)
        c["mode"] = mode
        rows.append(c)
    d = pd.concat(rows, ignore_index=True)
    d.to_csv(os.path.join(OUT, f"IPO323_lines_body_peaks_per_copy{suf}.tsv"), sep="\t", index=False, float_format="%.4g")
    g = []
    for (ln, gr), q in d.groupby(["line", "group"]):
        for m in MARKS:
            for metric, col in (("all_bp", f"pct_{m}"), ("mappable_bp", f"pctmap_{m}")):
                v = q[col].dropna()
                g.append({"line": ln, "group": gr, "mark": m, "metric": metric, "n": len(v), "mean": v.mean(),
                          "se": v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan, "median": v.median(),
                          "frac_any": (v > 0).mean() if len(v) else np.nan})
    G = pd.DataFrame(g)
    G.to_csv(os.path.join(OUT, f"IPO323_lines_body_peaks_groups{suf}.tsv"), sep="\t", index=False, float_format="%.4g")
    pr = []
    rng = np.random.default_rng(PERM_SEED)
    for ln, q in d.groupby("line"):
        for m in MARKS:
          for metric, col in (("all_bp", f"pct_{m}"), ("mappable_bp", f"pctmap_{m}")):
            gs = [x for x in GROUPS if q.loc[q.group == x, col].notna().any()]
            part = []
            for ga, gb in combinations(gs, 2):
                A = q[(q.group == ga) & q[col].notna()]
                B = q[(q.group == gb) & q[col].notna()]
                dm, pp = perm_mean_test(A[col].to_numpy(), B[col].to_numpy(), A.compartment.to_numpy(),
                                        B.compartment.to_numpy(), rng)
                part.append({"mark": m, "line": ln, "metric": metric, "group_a": ga, "group_b": gb, "n_a": len(A),
                             "n_b": len(B), "mean_diff": dm, "P_perm_mean": pp,
                             "P_pairwise_MWU": stats.mannwhitneyu(A[col], B[col]).pvalue,
                             "P_stratified": van_elteren(A[col].to_numpy(), B[col].to_numpy(),
                                                         A.compartment.to_numpy(), B.compartment.to_numpy())})
            if part:
                p = pd.DataFrame(part)
                for col in ("P_perm_mean", "P_pairwise_MWU", "P_stratified"):
                    k = p[col].notna()
                    p.loc[k, col + "_BH"] = bh(p.loc[k, col].to_numpy())
                pr.append(p)
    pd.concat(pr, ignore_index=True).to_csv(os.path.join(OUT, f"IPO323_lines_body_peaks_pairwise{suf}.tsv"), sep="\t",
                                            index=False, float_format="%.5g")
    # all bars of one panel (genotype x mark: parent and evolved line x groups) against each other: same group in
    # parent vs evolved = paired sign-flip permutation of the mean difference over the same copies (copy_id);
    # otherwise the stratified permutation test of the means; BH within the panel (genotype x mark x metric)
    pairs_l = {"WT": ("IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"),
               "+dim2": ("IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")}
    pp_rows = []
    for gt, (pl, el) in pairs_l.items():
        for m in MARKS:
            for metric, col in (("all_bp", f"pct_{m}"), ("mappable_bp", f"pctmap_{m}")):
                bars = [(ln, g_) for ln in (pl, el) for g_ in GROUPS
                        if d[(d.line == ln) & (d.group == g_)][col].notna().any()]
                part = []
                for (la, ga), (lb, gb) in combinations(bars, 2):
                    A = d[(d.line == la) & (d.group == ga) & d[col].notna()]
                    B = d[(d.line == lb) & (d.group == gb) & d[col].notna()]
                    diff = np.array([])
                    if ga == gb:
                        j = A.set_index("copy_id")[col].to_frame("a").join(B.set_index("copy_id")[col].rename("b"),
                                                                            how="inner").dropna()
                        diff = (j.a - j.b).to_numpy()
                    if len(diff) >= 3:                      # same copies in both lines (old passengers)
                        sg = rng.choice([-1.0, 1.0], (N_PERM, len(diff)))
                        null = (sg * diff).mean(1)
                        p_ = (np.sum(np.abs(null) >= abs(diff.mean()) - 1e-12) + 1) / (N_PERM + 1)
                        test, dm = "paired sign-flip", diff.mean()
                    else:
                        dm, p_ = perm_mean_test(A[col].to_numpy(), B[col].to_numpy(), A.compartment.to_numpy(),
                                                B.compartment.to_numpy(), rng)
                        test = "stratified permutation"
                    part.append({"genotype": gt, "mark": m, "metric": metric, "line_a": la, "group_a": ga,
                                 "line_b": lb, "group_b": gb, "test": test, "mean_diff": dm, "P": p_})
                if part:
                    q_ = pd.DataFrame(part)
                    q_["P_BH"] = bh(q_.P.to_numpy())
                    pp_rows.append(q_)
    pd.concat(pp_rows, ignore_index=True).to_csv(os.path.join(OUT, f"IPO323_lines_body_peaks_panel_pairwise{suf}.tsv"),
                                                 sep="\t", index=False, float_format="%.5g")

    # % of copies marked: >= MARKED_PCT % of the body in peaks (unique reads: of the mappable bp, pctmap_; all reads:
    # of all bp, pct_ - as Supp Fig 10b "auto"). All bars of a panel (genotype x mark: parent and evolved x groups)
    # against each other: same group parent vs evolved on the same copies = exact McNemar (binomial on the discordant
    # copies); otherwise Fisher's exact; BH per panel.
    mcol = (lambda m_: f"pctmap_{m_}") if reads == "unique" else (lambda m_: f"pct_{m_}")
    fr, fp = [], []
    for ln, q in d.groupby("line"):
        for m in MARKS:
            for gr in GROUPS:
                v = q.loc[q.group == gr, mcol(m)].dropna()
                if len(v):
                    k = int((v >= MARKED_PCT).sum())
                    lo, hi = stats.binomtest(k, len(v)).proportion_ci(0.95, method="wilson")
                    fr.append({"line": ln, "group": gr, "mark": m, "n": len(v), "n_marked": k,
                               "pct_marked": 100 * k / len(v), "ci_lo": 100 * lo, "ci_hi": 100 * hi,
                               "metric": "mappable_bp" if reads == "unique" else "all_bp"})
    for gt, (pl, el) in pairs_l.items():
        for m in MARKS:
            col = mcol(m)
            bars = [(ln, g_) for ln in (pl, el) for g_ in GROUPS if d[(d.line == ln) & (d.group == g_)][col].notna().any()]
            part = []
            for (la, ga), (lb, gb) in combinations(bars, 2):
                A = d[(d.line == la) & (d.group == ga) & d[col].notna()]
                B = d[(d.line == lb) & (d.group == gb) & d[col].notna()]
                test = "fisher"
                if ga == gb:
                    j_ = A.set_index("copy_id")[col].to_frame("a").join(B.set_index("copy_id")[col].rename("b"),
                                                                         how="inner").dropna()
                    if len(j_) >= 3:
                        ma, mb = j_.a >= MARKED_PCT, j_.b >= MARKED_PCT
                        b01, b10 = int((~ma & mb).sum()), int((ma & ~mb).sum())
                        p_ = stats.binomtest(b01, b01 + b10).pvalue if b01 + b10 else 1.0
                        test = "McNemar exact"
                if test == "fisher":
                    ka, na = int((A[col] >= MARKED_PCT).sum()), len(A)
                    kb, nb = int((B[col] >= MARKED_PCT).sum()), len(B)
                    p_ = stats.fisher_exact([[ka, na - ka], [kb, nb - kb]]).pvalue
                part.append({"genotype": gt, "mark": m, "line_a": la, "group_a": ga, "line_b": lb, "group_b": gb,
                             "test": test, "P": p_})
            if part:
                p_df = pd.DataFrame(part)
                p_df["P_BH"] = bh(p_df.P.to_numpy())
                fp.append(p_df)
    pd.DataFrame(fr).to_csv(os.path.join(OUT, f"IPO323_lines_body_marked{suf}.tsv"), sep="\t", index=False,
                            float_format="%.4g")
    pd.concat(fp, ignore_index=True).to_csv(os.path.join(OUT, f"IPO323_lines_body_marked_panel_pairwise{suf}.tsv"),
                                            sep="\t", index=False, float_format="%.5g")
    print(G[G.metric == "mappable_bp"].pivot_table(index=["group"], columns=["mark", "line"], values="mean")
          .round(1).to_string())


if __name__ == "__main__":
    import sys
    for rd in (sys.argv[1:] or ["unique", "all"]):
        main(rd)
