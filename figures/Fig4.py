#!/usr/bin/env python3
"""Figure 4 — do the new TE insertions and SNPs change the expression of nearby genes?

  a  genes at the new IPO323 WT insertion sites (all lines, Supp Fig 9 set): WT parent TPM of genes with an insertion
     inside / <= 3 kb 5' / <= 3 kb 3' against all genes (left; genes at an insertion carried by WT R3 SC2 = the RNA-seq
     colony, tall ticks + triangle, those of the other lines pale), % genes expressed in the WT parent (>= 1 CPM in >= 2 of 3 replicates, as PART2; right; Fisher vs all genes)
  b  genes next to the clean new insertions of WT R3 SC2, RNA log2FC WT R3 SC2 vs WT parent, by position class, against
     matched genes (same compartment, nearest in parent TPM and TE content, no new insertion / SNP within 5 kb):
       i    resampling: median log2FC of the targets (bar) vs the expected median (black line = mean, grey band = 95 %
            of N_DRAW draws of 1 matched gene / target)
       ii   fixed set: targets vs 5 matched genes per target (Mann-Whitney)
       iii  the same target genes in WT R3 SC2 (insertion) and +dim2 R2 SC1 (no insertion), Wilcoxon signed-rank;
            normalised log2FC = robust z per comparison (III_METRIC; raw log2FC version = Fig4_extra_b_iii_raw / _c_iii_raw)
       iv   % genes up (log2FC > 0; up / total in the bar); DESeq2 DEGs (padj < 0.05) up / down per class below the
            axis, genome-wide DEG rate of the tested genes in the corner: targets vs the null (95 % of the resampling draws)
  c  as b for the new SNPs of +dim2 R2 SC1 (RNA +dim2 R2 SC1 vs +dim2 parent; paired with WT R3 SC2)
  i / iv use the site-level permutation (I_TEST = "site"; matched-gene resampling -> Fig4_extra_*_gene_resampling).
  Extras: chromosome QC (median log2FC per chromosome), strength (TPM parent -> evolved per target gene vs distance from the site),
          ChIP vs RNA (Δ ChIP z vs RNA log2FC z per gene, all genes + targets).
  P on the plots: BH over the position classes of a set and test (GENE_tests.tsv P_BH); n < 3 classes are not tested.
Usage:  python Fig4.py  |  python Fig4.py --panel b  |  python Fig4.py --source-only
Upstream: RNA_06, GENE_01 (out/GENE).
"""
import os
import sys
import shutil
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style

FIG = "Fig4"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "GENE")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")

FS_M, FS_S, FS_XS, FS_PANEL = 7, 6, 5, 8
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.labelsize": FS_S, "ytick.labelsize": FS_S, "axes.labelsize": FS_M, "legend.fontsize": FS_S})
MM = 1 / 25.4
PAGE_W = 183
ROW_H = {"a": 48, "b": 54, "c": 54}

FILES = ["GENE_insertion_targets_all.tsv", "GENE_insertion_targets_summary.tsv", "GENE_all_genes.tsv",
         "GENE_targets.tsv", "GENE_matched_fixed.tsv", "GENE_resampling_null.tsv.gz", "GENE_tests.tsv",
         "GENE_balance.tsv", "GENE_site_permutation_null.tsv.gz", "GENE_chromosome_log2FC.tsv",
         "GENE_novel_SVs_RNA_lines.tsv", "GENE_SC2_insertion_sites.tsv"]
CLASSES = ["5' end", "inside", "3' side", "far upstream"]
CLASS_LAB = {"5' end": "5′ end\n(≤3 kb up\n+ 5′UTR)", "inside": "inside\n(CDS,\nintron)",
             "3' side": "3′ side\n(3′UTR +\n≤3 kb down)", "far upstream": "far up\n(3–5 kb)"}
CLASS_SHORT = {"5' end": "5′\nend", "inside": "in-\nside", "3' side": "3′\nside", "far upstream": "far\nup"}
CAT_KEYS = ["inside", "≤3 kb 5′", "≤3 kb 3′"]
CAT_COL = {"inside": style.sig(10), "≤3 kb 5′": style.sig(13), "≤3 kb 3′": style.sig(3)}
GENO_COL = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
SETS = {"b": ("TE", "WT", "+dim2", "WT R3 SC2", "+dim2 R2 SC1", "new insertion"),
        "c": ("SNP", "+dim2", "WT", "+dim2 R2 SC1", "WT R3 SC2", "new SNP")}
COL_MATCH = "#9a9a9a"
YLIM = (-3.2, 3.2)            # log2FC axis of b / c (points outside are drawn at the edge as triangles)
SHOW_P = "P_BH"               # "P_BH" or "P"
I_TEST = "site"               # i / iv null: "site" = site-level permutation (random placement of the sites, same
                              # compartment and TE / non-TE landing), "gene" = matched-gene resampling (-> extras)
III_METRIC = "z"              # iii: "z" = robust z per DESeq2 comparison ((log2FC - median) / (1.4826 MAD), all genes;
                              # removes genotype-wide shift / spread), "log2FC" = raw; the other one -> Fig4_extra_*_iii_*


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for f in FILES:
        p = os.path.join(IN, f)
        if os.path.exists(p):
            shutil.copy(p, os.path.join(SRC, f))
        else:
            print("missing", p)


def rd(f):
    return pd.read_csv(os.path.join(SRC, f), sep="\t", low_memory=False)


def _clean(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def _p(p):
    if not np.isfinite(p):
        return ""
    return f"P = {p:.3g}"


def _clip(v):
    v = np.asarray(v, float)
    return np.clip(v, YLIM[0] + 0.05, YLIM[1] - 0.05), (v < YLIM[0]) | (v > YLIM[1])


def _jit(n, w, seed):
    return np.random.default_rng(seed).uniform(-w, w, n)


def _test(R, s, cl, test):
    pre, suf = test if isinstance(test, tuple) else (test, "")
    x = R[(R.set == s) & (R["class"] == cl) & R.test.str.startswith(pre) & R.test.str.endswith(suf)]
    if not len(x):
        return None
    r = x.iloc[0]
    return r, (r[SHOW_P] if np.isfinite(r[SHOW_P]) else r.P)


# ------------------------------------------------------------------------------------------------ a
def panel_a(fig):
    H, S, G = rd("GENE_insertion_targets_all.tsv"), rd("GENE_insertion_targets_summary.tsv"), rd("GENE_all_genes.tsv")
    hg = H.drop_duplicates("gene")
    gs = fig.add_gridspec(1 + len(CAT_KEYS), 2, width_ratios=[2.3, 1], height_ratios=[3] + [0.5] * len(CAT_KEYS),
                          left=0.17, right=0.98, top=0.9, bottom=0.2, hspace=0.12, wspace=0.35)
    axH = fig.add_subplot(gs[0, 0])
    axR = [fig.add_subplot(gs[i + 1, 0], sharex=axH) for i in range(len(CAT_KEYS))]
    axB = fig.add_subplot(gs[:, 1])
    FLOOR = -2.0
    lx = lambda v: np.maximum(np.log10(np.asarray(v, float) + 1e-9), FLOOR)
    allg = G.TPM_IPO323_WT_parent.dropna()
    axH.hist(lx(allg), bins=np.arange(FLOOR - 0.1, 4.81, 0.2), color=style.GREY_MID, edgecolor="white", lw=0.3)
    axH.axvline(0, ls="--", c="k", lw=0.5)
    axH.set_ylabel("genes")
    axH.text(0.98, 0.95, f"all genes (n = {len(allg):,})", transform=axH.transAxes, ha="right", va="top",
             fontsize=FS_S, color="0.35")
    plt.setp(axH.get_xticklabels(), visible=False)
    _clean(axH)
    sc2g = set(H[H.in_R3_SC2.astype(str) == "True"].gene) if "in_R3_SC2" in H else set()
    for i, (ax, k) in enumerate(zip(axR, CAT_KEYS)):
        hk = hg[hg.category == k].dropna(subset=["TPM_WT_parent"])
        x = lx(hk.TPM_WT_parent)
        sc = hk.gene.isin(sc2g).to_numpy()
        ax.vlines(x[~sc], 0, 0.6, color=CAT_COL[k], lw=0.6, alpha=0.35)       # other lines' insertions
        ax.vlines(x[sc], 0, 1, color=CAT_COL[k], lw=0.9)                       # R3 SC2 (the RNA-seq colony)
        ax.scatter(x[sc], np.full(sc.sum(), 1.08), marker="v", s=6, color="k", lw=0, clip_on=False, zorder=4)
        ax.text(1.0, 0.5, f"{sc.sum()} R3 SC2", transform=ax.transAxes, ha="left", va="center", fontsize=FS_XS,
                color="k")
        ax.axvline(0, ls="--", c="k", lw=0.5)
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_ylabel(f"{k} (n = {len(x)})", rotation=0, ha="right", va="center", fontsize=FS_S, color=CAT_COL[k],
                      labelpad=3)
        for sp in ("left", "top", "right"):
            ax.spines[sp].set_visible(False)
        if ax is not axR[-1]:
            plt.setp(ax.get_xticklabels(), visible=False)
            ax.tick_params(axis="x", length=0)
            ax.spines["bottom"].set_visible(False)
    axR[-1].set_xticks([FLOOR, -1, 0, 1, 2, 3, 4])
    axR[-1].set_xticklabels(["n.d.", "0.1", "1", "10", "100", r"$10^3$", r"$10^4$"])
    axR[-1].set_xlabel("TPM, WT parent   (tall ticks + ▼ = insertion carried by WT R3 SC2; pale = other WT lines)")
    S = S.set_index("category").loc[["all genes"] + CAT_KEYS].reset_index()
    cols = [style.GREY_MID] + [CAT_COL[k] for k in CAT_KEYS]
    axB.bar(range(len(S)), S.pct_expressed, color=cols, edgecolor="k", lw=0.4, width=0.7)
    for i, r in S.iterrows():
        t = f"{int(r.n_expressed):,}/" + ("\n" if i == 0 else "") + f"{int(r.n_genes):,}"
        if i:
            t += "\n" + _p(r.P_Fisher)
        axB.text(i, r.pct_expressed + 2, t, ha="center", va="bottom", fontsize=FS_XS)
    axB.set_xticks(range(len(S)))
    axB.set_xticklabels(["all\ngenes", "inside", "≤3 kb\n5′", "≤3 kb\n3′"], fontsize=FS_S)
    axB.set_ylim(0, 125)
    axB.set_yticks([0, 25, 50, 75, 100])
    axB.set_ylabel("% genes expressed\n(≥ 1 CPM, WT parent)")
    _clean(axB)


# ------------------------------------------------------------------------------------------------ b / c
def _row(fig, key, iii=None, itest=None):
    iii = iii or III_METRIC
    itest = itest or I_TEST
    s, gt, ot, line, oline, what = SETS[key]
    T = rd("GENE_targets.tsv")
    T = T[T["set"].isin(["TE", "SNP"]) & T.log2FC_carrier.notna()]
    if "in_novel_DUP_DEL" in T:                                     # as the tests (GENE_01 DROP_SV_TARGETS)
        T = T[T.in_novel_DUP_DEL.astype(str) != "True"]
    M = rd("GENE_matched_fixed.tsv")
    M = M[M.set == s]
    nf = "GENE_site_permutation_null.tsv.gz" if itest == "site" else "GENE_resampling_null.tsv.gz"
    N = pd.read_csv(os.path.join(SRC, nf), sep="\t")
    N = N[N["set"].isin(["TE", "SNP"]) & N.null_median.notna()]
    t_med, t_up = (("site permutation: median", "site permutation: % up") if itest == "site" else
                   ("resampling: median", "resampling: % up"))
    R = rd("GENE_tests.tsv")
    cc, co = GENO_COL[gt], GENO_COL[ot]
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.8], left=0.075, right=0.99, top=0.84, bottom=0.27, wspace=0.42)
    ax = [fig.add_subplot(gs[0, i]) for i in range(4)]
    x = np.arange(len(CLASSES))
    for a in ax[:3]:
        a.axhline(0, ls="--", c="0.6", lw=0.5, zorder=0)
        a.set_ylim(*YLIM)
    # i: one range for both sets, based on their observed medians and null 95 % intervals
    vals = [0.25]
    for site_set in ("TE", "SNP"):
        for cl in CLASSES:
            v_ = T[(T["set"] == site_set) & (T["class"] == cl)].log2FC_carrier
            nn_ = N[(N["set"] == site_set) & (N["class"] == cl)].null_median
            if len(v_) >= 3:                               # untested classes (n < 3) do not set the range
                vals.append(abs(v_.median()))
            if len(nn_):
                vals += list(np.abs(np.percentile(nn_, [2.5, 97.5])))
    ylim0 = 1.45 * max(vals)
    ax[0].set_ylim(-ylim0, ylim0)
    T, N = T[T["set"] == s], N[N["set"] == s]
    bp = dict(widths=0.32, showfliers=False, medianprops=dict(color="k", lw=1.0), boxprops=dict(lw=0.5),
              whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5), patch_artist=True)
    for i, cl in enumerate(CLASSES):
        t = T[T["class"] == cl]
        v = t.log2FC_carrier.to_numpy()
        m = M[M["class"] == cl].log2FC_carrier.dropna().to_numpy()
        yv, ov = _clip(v)
        # i resampling
        if len(v):
            ax[0].bar(i, np.clip(np.median(v), -ylim0, ylim0), width=0.55, color=cc, edgecolor="k", lw=0.4, zorder=2,
                      alpha=1 if len(v) >= 3 else 0.35)
            nn = N[N["class"] == cl].null_median
            if len(nn):
                lo, hi = np.percentile(nn, [2.5, 97.5])
                ax[0].fill_between([i - 0.36, i + 0.36], lo, hi, color=COL_MATCH, alpha=0.35, lw=0, zorder=1)
                ax[0].hlines(nn.mean(), i - 0.36, i + 0.36, color="k", lw=1.0, zorder=3)
        # ii fixed set
        if len(v):
            for x0, vv, c, w in ((i - 0.18, v, cc, 0.07), (i + 0.18, m, COL_MATCH, 0.09)):
                if not len(vv):
                    continue
                b = ax[1].boxplot([vv], positions=[x0], **bp)
                b["boxes"][0].set(facecolor="white", edgecolor="k")
                yy, _ = _clip(vv)
                ax[1].scatter(x0 + _jit(len(vv), w, i + 7), yy, s=4 if c == COL_MATCH else 5, color=c, lw=0,
                              alpha=0.6 if c == COL_MATCH else 1, zorder=3)
        # iii paired
        pr = t[[f"{iii}_carrier", f"{iii}_other"]].dropna().set_axis(["log2FC_carrier", "log2FC_other"], axis=1)
        if len(pr):
            a_, _ = _clip(pr.log2FC_carrier)
            b_, _ = _clip(pr.log2FC_other)
            for y0, y1 in zip(a_, b_):
                ax[2].plot([i - 0.18, i + 0.18], [y0, y1], c="0.8", lw=0.4, zorder=1)
            ax[2].scatter(np.full(len(pr), i - 0.18), a_, s=5, color=cc, lw=0, zorder=3)
            ax[2].scatter(np.full(len(pr), i + 0.18), b_, s=5, color=co, lw=0, zorder=3)
            for x0, vv in ((i - 0.18, pr.log2FC_carrier), (i + 0.18, pr.log2FC_other)):
                ax[2].hlines(np.median(vv), x0 - 0.1, x0 + 0.1, color="k", lw=1.0, zorder=4)
        # iv % up
        if len(v):
            ax[3].bar(i - 0.17, 100 * (v > 0).mean(), width=0.32, color=cc, edgecolor="k", lw=0.4)
            nu = N[N["class"] == cl].null_pct_up
            if len(nu):
                lo, hi = np.percentile(nu, [2.5, 97.5])
                ax[3].bar(i + 0.17, nu.mean(), width=0.32, color=COL_MATCH, edgecolor="k", lw=0.4)
                ax[3].errorbar(i + 0.17, nu.mean(), yerr=[[nu.mean() - lo], [hi - nu.mean()]], fmt="none",
                               ecolor="k", elinewidth=0.6, capsize=1.5)
        # n and P
        for a, test, ytxt in ((ax[0], t_med, ylim0 - 0.05), (ax[1], "fixed: log2FC", YLIM[1]),
                              (ax[2], ("paired: " + line, " [z]" if iii == "z" else "Wilcoxon"), YLIM[1]), (ax[3], t_up, 100)):
            r = _test(R, s, cl, test)
            if r is not None:
                a.text(i, ytxt * (1.02 if a is ax[3] else 1) + (0 if a is ax[3] else 0.05),
                       _p(r[1]).replace("P = ", "") if a is ax[3] else _p(r[1]),
                       ha="center", va="bottom", fontsize=FS_XS - (1 if a is ax[3] else 0))
        nlab = f"n={len(v)}"
        for a in ax[1:3]:
            a.text(i, YLIM[0] + 0.1, nlab, ha="center", va="bottom", fontsize=FS_XS, color="0.4")
        ax[0].text(i, -ylim0 * 0.97, nlab, ha="center", va="bottom", fontsize=FS_XS, color="0.4")
        if len(v):
            k_ = int((v > 0).sum())
            ax[3].text(i - 0.17, 100 * k_ / len(v) / 2, f"{k_}/{len(v)}", rotation=90, ha="center", va="center",
                       fontsize=FS_XS - 1, color="k")
            pa = t.padj_carrier.to_numpy()
            du = int(((pa < 0.05) & (v > 0)).sum())
            dd = int(((pa < 0.05) & (v < 0)).sum())
            ax[3].text(i, 111, f"{du}↑{dd}↓", ha="center", va="bottom", fontsize=FS_XS - 1, color="k")
    for a in ax:
        a.set_xticks(x)
        a.set_xticklabels([CLASS_LAB[c] if a is not ax[3] else CLASS_SHORT[c] for c in CLASSES], fontsize=FS_XS)
        a.set_xlim(-0.6, len(CLASSES) - 0.4)
        _clean(a)
    ax[0].set_ylabel(f"median RNA log2FC,\n{line} vs parent")
    ax[2].set_ylabel("normalised log2FC,\nevolved vs own parent" if iii == "z" else
                     "RNA log2FC,\nevolved vs own parent")
    ax[3].set_ylim(0, 126)
    ax[3].set_yticks([0, 25, 50, 75, 100])
    ax[3].axhline(50, ls=":", c="0.6", lw=0.5)
    ax[3].set_ylabel("% genes up (P above bars)")
    G = rd("GENE_all_genes.tsv")
    g = G[[f"log2FC_{gt}", f"padj_{gt}"]].dropna()
    ax[3].text(-0.55, 119, f"DEGs (padj < 0.05); all tested genes {100 * (g[f'padj_{gt}'] < 0.05).mean():.1f} %",
               ha="left", va="bottom", fontsize=FS_XS - 1, color="0.3")
    ax[3].axhline(108, c="0.8", lw=0.4)
    ttl = ["i  median vs random sites (10,000 permutations)" if itest == "site" else
           "i  median vs matched genes (1,000 draws)", "ii  fixed matched set (5 / target)",
           f"iii  same genes, {line} vs {oline}",
           "iv  % up vs random sites" if itest == "site" else "iv  % up vs matched draws"]
    for a, t_ in zip(ax, ttl):
        a.set_title(t_, loc="left", fontsize=FS_S, pad=8)
    h = [Line2D([], [], marker="o", ls="", ms=3, color=cc, label=f"genes at a {what} of {line}"),
         Line2D([], [], marker="o", ls="", ms=3, color=COL_MATCH, label="matched genes"),
         (Patch(fc=COL_MATCH, alpha=0.35, lw=0), Line2D([], [], color="k", lw=1.0)),
         Line2D([], [], marker="o", ls="", ms=3, color=co, label=f"same genes in {oline} (no {what.split()[-1]})")]
    labs = [f"genes at a {what} of {line}", "matched genes",
            "expected (mean, 95 % of random-site permutations)" if itest == "site" else
            "expected (mean, 95 % of matched draws)",
            f"same genes in {oline} (no {what.split()[-1]})"]
    from matplotlib.legend_handler import HandlerTuple
    fig.legend(handles=h, labels=labs, loc="lower center", ncol=4, frameon=False, fontsize=FS_S,
               bbox_to_anchor=(0.5, 0.0), handler_map={tuple: HandlerTuple(ndivide=1)})


def panel_b(fig):
    _row(fig, "b")


def panel_c(fig):
    _row(fig, "c")


# ------------------------------------------------------------------------------------------------ extras
def panel_chrom_qc(fig):
    """QC: median log2FC of all genes per chromosome, WT R3 SC2 and +dim2 R2 SC1 (stars: BH < 0.05 vs the others)."""
    Q = rd("GENE_chromosome_log2FC.tsv")
    ax = fig.add_subplot(111)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.88, bottom=0.2)
    ch = sorted(Q.chrom.unique(), key=lambda c: int(c.split("_")[0]))
    x = np.arange(len(ch))
    for j, (gt, dx) in enumerate((("WT", -0.18), ("+dim2", 0.18))):
        q = Q[Q.genotype == gt].set_index("chrom").reindex(ch)
        ax.bar(x + dx, q.median_log2FC, width=0.34, color=GENO_COL[gt], edgecolor="k", lw=0.3,
               label=q.line.dropna().iloc[0])
        for i, (v, pb) in enumerate(zip(q.median_log2FC, q.P_BH)):
            if np.isfinite(pb) and pb < 0.05:
                ax.text(i + dx, v + (0.01 if v >= 0 else -0.01), "*", ha="center", va="bottom" if v >= 0 else "top",
                        fontsize=FS_S)
    ax.axhline(0, c="k", lw=0.5)
    acc = [i for i, c in enumerate(ch) if int(c.split("_")[0]) >= 14]
    if acc:
        ax.axvspan(min(acc) - 0.5, max(acc) + 0.5, color=style.GREY_LIGHT, zorder=0, lw=0)
        ax.text((min(acc) + max(acc)) / 2, ax.get_ylim()[1], "accessory", ha="center", va="bottom", fontsize=FS_S)
    ax.set_xticks(x)
    ax.set_xticklabels([c.split("_")[0] for c in ch], fontsize=FS_S)
    ax.set_xlabel("chromosome")
    ax.set_ylabel("median log2FC, all genes\n(evolved vs own parent)")
    ax.legend(frameon=False, fontsize=FS_S, loc="upper left")
    _clean(ax)


DODGE_DX = 0.13              # strength plot: min. x distance (kb) between genes whose TPM ranges overlap
DODGE_DY = 0.25              # ... overlap = parent-evolved ranges closer than this (log10 TPM)


def _dodge(x, ys):
    """shift points sideways (alternately right / left, steps of DODGE_DX) until no earlier point with an overlapping
    y range (min-max over the rows of ys, +- DODGE_DY) lies closer than DODGE_DX."""
    lo, hi = np.nanmin(ys, axis=0) - DODGE_DY, np.nanmax(ys, axis=0) + DODGE_DY
    out = np.array(x, float)
    placed = []
    for i in np.argsort(x):
        for k in range(60):
            xi = x[i] + DODGE_DX * ((k + 1) // 2) * (1 if k % 2 else -1) * (k > 0)
            if all(abs(xi - out[j]) >= DODGE_DX or hi[i] < lo[j] or lo[i] > hi[j] for j in placed):
                break
        out[i] = xi
        placed.append(i)
    return out


TPM_COLS = {"WT": ("TPM_IPO323_WT_parent", "TPM_IPO323_WT_18C_R3_SC2"),
            "+dim2": ("TPM_IPO323_dim2_parent", "TPM_IPO323_dim2_18C_R2_SC1")}


def panel_strength(fig, key="b", in_line="carrier"):
    """how strongly the target genes change vs their position relative to the site: x = signed distance (kb) from the
    gene (negative = site upstream of the gene start, 0 = inside the gene, positive = downstream of the gene end), y =
    TPM, arrow from the parent (grey) to the evolved line (circle; filled = padj < 0.05). in_line "carrier": the line with
    the site; "other": the same genes in the other genotype's parent / evolved line (no site there). Gene x positions
    (incl. the sideways dodge) are the same in both versions."""
    ax = fig.add_subplot(111)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.88, bottom=0.33)
    strength_ax(ax, key, in_line)


def strength_ax(ax, key="b", in_line="carrier", legend=True, title=True, label_genes=True, ylim=None):
    """panel_strength on a given axis (also used by SuppFig9)."""
    s, gt, ot, line, oline, what = SETS[key]
    G = rd("GENE_all_genes.tsv").set_index("gene")
    T = rd("GENE_targets.tsv")
    T = T[(T.set == s) & T.log2FC_carrier.notna()]
    if "in_novel_DUP_DEL" in T:
        T = T[T.in_novel_DUP_DEL.astype(str) != "True"]
    up = T.pos.str.startswith("up")
    down = T.pos.str.startswith("down")
    xk = np.where(up, -T.distance / 1000, np.where(down, T.distance / 1000, 0.0))
    inside = ~(up | down).to_numpy()
    xk = xk + np.where(inside, np.random.default_rng(5).uniform(-0.12, 0.12, len(T)), 0)
    ax.axvspan(-0.25, 0.25, color=style.GREY_LIGHT, lw=0, zorder=0)
    ax.axvspan(-5.2, -3, color="#f2f2f2", lw=0, zorder=0)
    tp = {g_: [np.log10(G[c].reindex(T.gene).to_numpy() + 0.1) for c in TPM_COLS[g_]] for g_ in (gt, ot)}
    xk = _dodge(xk, np.vstack(tp[gt] + tp[ot]))                     # same positions in both versions
    shown = gt if in_line == "carrier" else ot
    lp, le = tp[shown]
    pj = G[f"padj_{shown}"].reindex(T.gene).to_numpy()
    l2s = G[f"log2FC_{shown}_all"].reindex(T.gene).to_numpy()
    ln_ = line if in_line == "carrier" else oline
    sig = pj < 0.05
    for x0, a_, b_, l2 in zip(xk, lp, le, l2s):
        if np.isfinite(a_) and np.isfinite(b_) and abs(b_ - a_) > 0.02:
            ax.annotate("", xy=(x0, b_), xytext=(x0, a_), zorder=2,
                        arrowprops=dict(arrowstyle="-|>", lw=0.6, mutation_scale=5, shrinkA=0, shrinkB=2,
                                        color=style.sig(6) if l2 > 0 else style.sig(13)))
    ax.scatter(xk, lp, s=7, color="0.55", lw=0, zorder=3, label=f"{'WT' if shown == 'WT' else '+dim2'} parent")
    ax.scatter(xk[~sig], le[~sig], s=14, facecolor="white", edgecolor=GENO_COL[shown], lw=0.7, zorder=4,
               label=f"{ln_}, padj ≥ 0.05")
    ax.scatter(xk[sig], le[sig], s=14, color=GENO_COL[shown], edgecolor="k", lw=0.3, zorder=5,
               label=f"{ln_}, padj < 0.05")
    for x0, y0, g, sg in zip(xk, le, T.gene, sig):
        if sg and label_genes:
            ax.annotate(g.replace("ZtIPO323_", ""), (x0, y0), xytext=(3, 4), textcoords="offset points",
                        fontsize=FS_XS - 1, va="bottom", ha="left")
    ax.set_yticks([-1, 0, 1, 2, 3, 4])
    ax.set_yticklabels(["0.1", "1", "10", "100", "10³", "10⁴"])
    ax.set_xlim(-5.2, 3.2)
    ax.set_xticks([-5, -4, -3, -2, -1, 0, 1, 2, 3])
    ax.set_xticklabels(["5", "4", "3", "2", "1", "in\ngene", "1", "2", "3"])
    if ylim is not None:
        ax.set_ylim(*ylim)
    yl = ax.get_ylim()
    for x0, t_ in ((-4.1, "far upstream"), (-1.5, "upstream (5′ end)"), (1.5, "downstream (3′ side)")):
        ax.text(x0, yl[1], t_, ha="center", va="bottom", fontsize=FS_S)
    ax.set_xlabel(f"distance of the {what} from the gene (kb)")
    if title:
        ax.set_title(f"genes at a {what} of {line}" + ("" if in_line == "carrier" else
                     f", shown in {oline} (no {what.split()[-1]}): own parent → {oline}"), loc="left",
                     fontsize=FS_S, pad=14)
    ax.set_ylabel("TPM")
    _clean(ax)
    if not legend:
        return ax
    ax.legend(handles=ax.get_legend_handles_labels()[0] + [Line2D([], [], color=style.sig(6), lw=0.8, label="up"),
                                                          Line2D([], [], color=style.sig(13), lw=0.8, label="down")],
              frameon=False, fontsize=FS_XS, loc="upper center", ncol=5, bbox_to_anchor=(0.45, -0.3))
    _clean(ax)



def panel_chip_rna(fig, key="b"):
    """ChIP change vs RNA change per gene (both genome-normalised z, evolved - parent): all genes (grey density) and
    the target genes (by class); Spearman rho for each."""
    from scipy import stats as st
    s, gt, ot, line, oline, what = SETS[key]
    G = rd("GENE_all_genes.tsv")
    T = rd("GENE_targets.tsv")
    T = T[(T.set == s) & T.z_carrier.notna()]
    cols = {"5' end": style.sig(13), "inside": style.sig(10), "3' side": style.sig(3), "far upstream": "#9a9a9a"}
    gs = fig.add_gridspec(1, 3, left=0.07, right=0.99, top=0.85, bottom=0.22, wspace=0.3)
    for j, m in enumerate(["H3K4me2", "H3K9me3", "H3K27me3"]):
        ax = fig.add_subplot(gs[0, j])
        c = f"chip_delta_{gt}_{m}"
        if c not in G:
            ax.text(0.5, 0.5, "run CHIP_11 first", ha="center", transform=ax.transAxes)
            continue
        g = G[[c, f"z_{gt}"]].dropna()
        ax.hexbin(g[c], g[f"z_{gt}"], gridsize=40, cmap="Greys", bins="log", mincnt=1, extent=(-3, 3, -5, 5),
                  linewidths=0)
        t = T[[f"chip_delta_{m}", "z_carrier", "class"]].dropna()
        for cl, d in t.groupby("class"):
            ax.scatter(d[f"chip_delta_{m}"], d.z_carrier, s=8, color=cols.get(cl, "k"), edgecolor="k", lw=0.2,
                       zorder=3, label=cl)
        ra = st.spearmanr(g[c], g[f"z_{gt}"])
        rt = st.spearmanr(t[f"chip_delta_{m}"], t.z_carrier) if len(t) >= 5 else (np.nan, np.nan)
        ax.text(0.02, 0.98, f"all genes ρ = {ra[0]:.2f}\ntargets ρ = {rt[0]:.2f} ({_p(rt[1])})",
                transform=ax.transAxes, ha="left", va="top", fontsize=FS_XS)
        ax.axhline(0, c="0.6", lw=0.4)
        ax.axvline(0, c="0.6", lw=0.4)
        ax.set_xlim(-3, 3)
        ax.set_ylim(-5, 5)
        ax.set_xlabel(f"Δ {m} (z), {line} − parent")
        if j == 0:
            ax.set_ylabel(f"RNA log2FC (z), {line}")
            ax.legend(frameon=False, fontsize=FS_XS, loc="lower right", markerscale=1)
        _clean(ax)


PAGE_PANELS = {"a": (panel_a, (PAGE_W, ROW_H["a"])), "b": (panel_b, (PAGE_W, ROW_H["b"])),
               "c": (panel_c, (PAGE_W, ROW_H["c"]))}
EXTRA = {"_extra_b_iii_raw": (lambda f: _row(f, "b", "log2FC"), (PAGE_W, ROW_H["b"])),
         "_extra_c_iii_raw": (lambda f: _row(f, "c", "log2FC"), (PAGE_W, ROW_H["c"])),
         "_extra_b_gene_resampling": (lambda f: _row(f, "b", itest="gene"), (PAGE_W, ROW_H["b"])),
         "_extra_c_gene_resampling": (lambda f: _row(f, "c", itest="gene"), (PAGE_W, ROW_H["c"])),
         "_extra_chrom_qc": (panel_chrom_qc, (PAGE_W, 45)),
         "_extra_b_strength": (lambda f: panel_strength(f, "b"), (PAGE_W, 62)),
         "_extra_c_strength": (lambda f: panel_strength(f, "c"), (PAGE_W, 62)),
         "_extra_b_strength_dim2": (lambda f: panel_strength(f, "b", "other"), (PAGE_W, 62)),
         "_extra_c_strength_WT": (lambda f: panel_strength(f, "c", "other"), (PAGE_W, 62)),
         "_extra_b_chip_rna": (lambda f: panel_chip_rna(f, "b"), (PAGE_W, 55))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, (w, h) = {**PAGE_PANELS, **EXTRA}[p]
    fig = plt.figure(figsize=(w * MM, h * MM))
    fn(fig)
    if p in PAGE_PANELS:
        fig.text(0.004, 0.995, p, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    save(fig, f"{FIG}{p}")


def draw_page():
    fig = plt.figure(figsize=(PAGE_W * MM, sum(ROW_H.values()) * MM))
    rows = fig.subfigures(3, 1, height_ratios=[ROW_H[k] for k in ("a", "b", "c")], hspace=0.0)
    for sfig, lab in zip(rows, ("a", "b", "c")):
        PAGE_PANELS[lab][0](sfig)
        sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    save(fig, FIG)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PAGE_PANELS) + list(EXTRA))
    ap.add_argument("--source-only", action="store_true")
    ap.add_argument("--extra", action="store_true",
                    help="also draw the diagnostic panels that are not on the page")
    a = ap.parse_args()
    if os.path.isdir(IN):
        build_source()
    if a.source_only:
        return
    if a.panel:
        draw_panel(a.panel)
        return
    for p in PAGE_PANELS:
        draw_panel(p)
    draw_page()
    if a.extra:                       # diagnostics last: one of them
        for p in EXTRA:               # failing must not lose the page
            draw_panel(p)


if __name__ == "__main__":
    sys.exit(main())