#!/usr/bin/env python3
"""Supplementary Figure 1 — Dim2-dependent CpG methylation in the parents.

  a  Δ CpG methylation (mutant − WT) per genomic context (CDS / TE / intergenic), per strain
  b  share of per-TE-copy Δ variance explained by TE classification and copy length (variance partition, LMM)
  c  TE copy length vs Dim2-dependent gain: copies per length bin (affected / not) and % affected
  d  per-copy Δ (mutant − WT) for TE families with >= 20 copies in >= 1 strain
Contrast in a and d: mutant − WT (IPO323/ST99CH_3D7: mutant = +dim2 -> gain; IR01_26b/IR01_48b: mutant = Δdim2 -> loss).
Panel b uses Δ in the Dim2 direction (+dim2 − −dim2), as in the variance-partition model.

Two steps:
  1. source data  : FINAL/local/out/*  ->  figures/source_data/SuppFig1/SuppFig1{a,b,c}_*.tsv
                    (only subsetting / reshaping; all heavy computation and statistics are in FINAL/local/)
  2. plots        : each panel is drawn ONLY from its source-data file(s) -> figures/output/

Usage:
  python SuppFig1.py                 rebuild source data (if FINAL/local/out exists), draw all panels + full figure
  python SuppFig1.py --panel c       draw one panel from the existing source data (no rebuild)
  python SuppFig1.py --source-only   only rebuild the source data
Upstream (run first, only when the HPC data change):
  FINAL/local/5mC_01_parent_contexts.py   -> panel a
  FINAL/local/5mC_02_parent_TE_copies.py  -> panels b, c, d
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
"""
import os
import sys
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style                                                      # shared colours (figures/style.py)
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

FIG = "SuppFig1"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")

STRAIN_ORDER = ["IPO323", "3D7", "IR0126B", "IR0148B"]
WT_DIM2_STATUS = {"IPO323": "-dim2", "3D7": "-dim2", "IR0126B": "+dim2", "IR0148B": "+dim2"}
CONTEXTS = ["CDS", "TE", "intergenic"]

# ---- style (MetBrewer Signac); Nature Communications artwork specs: double column 183 mm wide, <= 247 mm high,
#      Arial/Helvetica, text 5-7 pt, panel labels 8 pt bold lowercase, vector PDF with editable text
FS_L, FS_M, FS_S, FS_FAM, FS_PANEL = 7, 7, 6, 5, 8           # font sizes (pt): labels, ticks, small text, family names, panel letters
A4_W = 183 / 25.4                                            # full-figure width (in) = 183 mm
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
CONTEXT_COLORS = {"CDS": style.sig(14), "TE": style.sig(12), "intergenic": style.sig(2)}   # as Fig 3a (gene, TE, intergenic)
CONTEXT_MARKERS = {"CDS": "o", "TE": "o", "intergenic": "o"}
VC_COLORS = {"isolate": "#a6a6a6", "copy length": "#fe9b00", "order": "#1f6e9c", "class | order": "#2b9b81", "family | class": "#9b3441",
             "family × isolate": "#de597c", "residual": "#e5e5e5", "classification (order + class + family)": "#000000",
             "classification + copy length": "#555555"}
ORDER_SEQUENCE = ["LTR", "LINE", "SINE", "PLE", "DNA", "MITE", "RC"]
ORDER_COLORS = {**style.ORDER_COLORS, "LINE": style.sig(12)}   # LINE blue
DIVERGING = LinearSegmentedColormap.from_list("signac_div", [style.HEAT_NEG, style.HEAT_MID, style.HEAT_POS])
MISSING_COLOR = "#e5e5e5"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "svg.fonttype": "none"})

# ---- panel parameters
A_MAX_POINTS, A_JITTER, SEED = 3000, 0.09, 0     # a: points shown per strain x context (display only)
D_FAMILY_PREFIX = "ZYMTRI_2023_FAMILY_"          # d: shared-library families only (RND-* are assembly-specific)
D_MIN_COPIES = 20                                # d: >= this many paired copies in >= 1 strain
D_VLIM = 75                                      # d: colour scale clipped at +/- this (% points)
LEN_MARK = 500                                   # c, d: blue dashed reference line at this copy length (bp)
C_SCALE = "linear"                               # c: length axis, "linear" or "log"
C_BIN_BP, C_MAX_BP = 100, 3000                   # c (linear): 100 bp bins up to 3 kb, longer copies in one "> 3 kb" bin
C_BINS_LOG = np.round(np.arange(1.0, 4.61, 0.15), 2)  # c (log): log10(bp) bin edges (10 bp .. ~40 kb)
C_MIN_N_BIN = 20                                 # c: % affected drawn only for bins with >= this many copies

FILES = {"a_points": "SuppFig1a_delta_per_feature.tsv", "a_summary": "SuppFig1a_delta_summary.tsv",
         "b_vc": "SuppFig1b_variance_partition.tsv", "b_perm": "SuppFig1b_permutation.tsv",
         "c_bins": "SuppFig1c_TE_length_bins.tsv", "d_copies": "SuppFig1d_TE_copies.tsv"}


def src(key):
    return os.path.join(SRC, FILES[key])


# =====================================================================================================
# 1. source data
# =====================================================================================================
def build_source():
    os.makedirs(SRC, exist_ok=True)
    # a — every paired feature (the points; mean and CI are over all of them) + the summary statistics
    f = pd.read_csv(f"{LOCAL_OUT}/5mC_parent_context_per_feature.tsv.gz", sep="\t")
    f = f.dropna(subset=["delta_mut_wt"])[["strain", "context", "chrom", "start", "end", "n_cpg_minus", "n_cpg_plus",
                                           "meth_wt", "meth_mut", "delta_mut_wt"]]
    f.to_csv(src("a_points"), sep="\t", index=False, float_format="%.4g")
    pd.read_csv(f"{LOCAL_OUT}/5mC_parent_context_summary.tsv", sep="\t").to_csv(src("a_summary"), sep="\t", index=False)
    # b — variance components and the permutation test
    pd.read_csv(f"{LOCAL_OUT}/5mC_parent_TE_variance_partition.tsv", sep="\t").to_csv(src("b_vc"), sep="\t", index=False)
    pd.read_csv(f"{LOCAL_OUT}/5mC_parent_TE_variance_permutation.tsv", sep="\t").to_csv(src("b_perm"), sep="\t", index=False)
    # d — paired copies of the shared families with >= D_MIN_COPIES copies in >= 1 strain
    t = pd.read_csv(f"{LOCAL_OUT}/5mC_parent_TE_per_copy.tsv", sep="\t")
    t = t[t.paired.astype(bool) & t.family.str.startswith(D_FAMILY_PREFIX)]
    n = t.groupby(["family", "strain"]).size().unstack().reindex(columns=STRAIN_ORDER).fillna(0)
    keep = n.index[n.max(axis=1) >= D_MIN_COPIES]
    t = t[t.family.isin(keep)]
    t[["strain", "family", "te_class", "order", "chrom", "start", "end", "len_bp", "meth_wt", "meth_mut",
       "delta_mut_wt", "delta", "affected"]].to_csv(src("d_copies"), sep="\t", index=False, float_format="%.4g")
    # c — all paired copies (all families), counts per log10-length bin + % affected with 95% Wilson interval
    t = pd.read_csv(f"{LOCAL_OUT}/5mC_parent_TE_per_copy.tsv", sep="\t")
    t = t[t.paired.astype(bool)].copy()
    if C_SCALE == "log":
        edges = 10 ** C_BINS_LOG
    else:
        edges = np.append(np.arange(0, C_MAX_BP + 1, C_BIN_BP), np.inf)
    t["bin"] = pd.cut(t.len_bp, edges, right=False)
    g = t.groupby(["strain", "bin"], observed=False).agg(n=("affected", "size"), n_affected=("affected", "sum")).reset_index()
    g["lo_bp"] = [b.left for b in g.bin]
    g["hi_bp"] = [b.right for b in g.bin]
    g.insert(0, "scale", C_SCALE)
    n = g.n.replace(0, np.nan).to_numpy(float)
    k = g.n_affected.to_numpy(float)
    p_, z = k / n, 1.96
    c, h = (p_ + z ** 2 / (2 * n)) / (1 + z ** 2 / n), z * np.sqrt(p_ * (1 - p_) / n + z ** 2 / (4 * n ** 2)) / (1 + z ** 2 / n)
    g["pct_affected"], g["ci_lo"], g["ci_hi"] = 100 * p_, 100 * (c - h), 100 * (c + h)
    g.drop(columns="bin").to_csv(src("c_bins"), sep="\t", index=False, float_format="%.4g")
    print(f"Source data -> {SRC}  (c: {len(t)} copies; d: {len(keep)} families)")


# =====================================================================================================
# 2. panels (each reads only its own source-data file)
# =====================================================================================================
MUTANT = {s: "+dim2" if w == "-dim2" else "Δdim2" for s, w in WT_DIM2_STATUS.items()}


def wt_label(s):
    return f"{style.strain_label(s)}\n({MUTANT[s]} vs WT)"


def panel_a(fig):
    pts = pd.read_csv(src("a_points"), sep="\t")
    summ = pd.read_csv(src("a_summary"), sep="\t")
    ax = fig.add_subplot(111)
    offs = {"CDS": -0.25, "TE": 0.0, "intergenic": 0.25}
    rng = np.random.default_rng(SEED)
    for i, s in enumerate(STRAIN_ORDER):
        for ctx in CONTEXTS:
            d = pts[(pts.strain == s) & (pts.context == ctx)].delta_mut_wt.to_numpy()
            r = summ[(summ.strain == s) & (summ.context == ctx)].iloc[0]
            if len(d) > A_MAX_POINTS:
                d = rng.choice(d, A_MAX_POINTS, replace=False)
            ax.scatter(i + offs[ctx] + rng.uniform(-A_JITTER, A_JITTER, len(d)), d, s=1.2, color=CONTEXT_COLORS[ctx],
                       alpha=0.25, linewidths=0, rasterized=True, zorder=2)
            ax.plot(i + offs[ctx], r.delta_mean, marker=CONTEXT_MARKERS[ctx], color=CONTEXT_COLORS[ctx],
                    mec="black", mew=0.6, ms=4.5, ls="none", zorder=4)
            ax.errorbar(i + offs[ctx], r.delta_mean, yerr=[[r.delta_mean - r.delta_ci_lo], [r.delta_ci_hi - r.delta_mean]],
                        fmt="none", ecolor="black", elinewidth=0.8, capsize=2, zorder=5)
    ax.axhline(0, color="grey", ls=":", lw=1, zorder=1)
    ax.set_xticks(range(len(STRAIN_ORDER)))
    ax.set_xticklabels([wt_label(s) for s in STRAIN_ORDER], fontsize=FS_L)
    ax.set_ylabel("Δ CpG methylation\n(mutant − WT, % points)", fontsize=FS_L)
    ax.set_ylim(-100, 100)
    ax.set_yticks(range(-100, 101, 50))
    ax.tick_params(labelsize=FS_S)
    ax.legend(handles=[Line2D([0], [0], marker=CONTEXT_MARKERS[c], color="none", markerfacecolor=CONTEXT_COLORS[c],
                              markeredgecolor="black", markersize=4.5, label=c) for c in CONTEXTS],
              frameon=False, fontsize=FS_M, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.17, top=0.93)


def panel_b(fig):
    m = "with length"
    v = pd.read_csv(src("b_vc"), sep="\t").query("model == @m").set_index("component")
    q = pd.read_csv(src("b_perm"), sep="\t").query("model == @m").set_index("statistic").value
    cl, cll = "classification (order + class + family)", "classification + copy length"
    comps = ["isolate", "copy length", "order", "class | order", "family | class", "family × isolate", "residual", cl, cll]
    labels = {cl: "classification", cll: "classification + length",   # classification = order + class + family
              "isolate": "strain", "family × isolate": "family × strain"}     # display names (local/out keeps "isolate")
    ax = fig.add_subplot(111)
    for y, k in enumerate(comps):
        ax.hlines(y, v.loc[k, "ci_lo"], v.loc[k, "ci_hi"], color="black", lw=1.0)
        ax.scatter(v.loc[k, "share"], y, s=22, linewidths=0.6, color=VC_COLORS[k], edgecolor="black", zorder=3,
                   marker="D" if k in (cl, cll) else "o")
    ax.axvline(0.5, color="black", ls="--", lw=0.8)
    ax.axhline(len(comps) - 2.5, color="#bbbbbb", lw=0.6)
    ax.set_yticks(range(len(comps)))
    ax.set_yticklabels([labels.get(k, k) for k in comps], fontsize=FS_S, linespacing=0.95)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of per-copy Δ variance (95% CI)", fontsize=FS_L)
    ax.tick_params(axis="x", labelsize=FS_S)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#e5e5e5", zorder=0)
    ax.set_title(f"LMM (REML): Δ ~ strain + class + length + (1 | family) + (1 | family × strain)\n"
                 f"{int(v.n_copies.iloc[0])} copies, {int(v.n_families.iloc[0])} families; "
                 f"95% CI: {int(v.n_boot_ok.iloc[0])} family bootstraps",
                 fontsize=FS_S, loc="right", pad=3, linespacing=1.1)
    fig.subplots_adjust(left=0.37, right=0.96, bottom=0.17, top=0.84)


def text_color(c):
    r, g, b = to_rgb(c)
    return "black" if 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.5 else "white"


def panel_heatmap(fig):
    t = pd.read_csv(src("d_copies"), sep="\t")
    t["affected"] = t.affected.astype(float)
    fam_class = t.groupby("family").te_class.agg(lambda x: x.value_counts().index[0])
    fam_order = fam_class.str.split("/").str[0]
    ncp = t.groupby(["family", "strain"]).size().unstack().reindex(columns=STRAIN_ORDER).fillna(0)
    flen = t.groupby("family").len_bp                     # copy length, all strains pooled
    med_len = flen.median()
    present = set(fam_order)
    order_seq = ([o for o in ORDER_SEQUENCE if o in present] + sorted(o for o in present if o not in ORDER_SEQUENCE
                 and o != "Unknown") + (["Unknown"] if "Unknown" in present else []))
    # within each order, families from short to long median copy length (as the length axis of panel c)
    cols = [f for o in order_seq for f in sorted(fam_order.index[fam_order == o], key=lambda f: med_len[f])]
    order_color = {o: ORDER_COLORS.get(o, style.GREY_MID) for o in order_seq}
    n_fam, H = len(cols), int(ncp.max().max())

    gs = fig.add_gridspec(len(STRAIN_ORDER) + 2, 2, height_ratios=[0.36, 0.09] + [1] * len(STRAIN_ORDER),
                          width_ratios=[1, 0.012], hspace=0.06, wspace=0.02, top=0.93, bottom=0.17,
                          left=0.1, right=0.93)
    # slim track: median copy length per family (line) with IQR (band), log scale
    axl = fig.add_subplot(gs[0, 0])
    xl = np.arange(n_fam)
    axl.fill_between(xl, flen.quantile(0.25).reindex(cols), flen.quantile(0.75).reindex(cols), color="#c9c9c9",
                     step="mid", linewidth=0)
    axl.plot(xl, med_len.reindex(cols), color="black", lw=0.8, drawstyle="steps-mid")
    axl.set_yscale("log")
    axl.set_ylim(50, 3e4)
    axl.axhline(LEN_MARK, color=style.COL_LINE, lw=0.7, ls="--", zorder=3)
    axl.set_yticks([100, 1000, 10000])
    axl.set_yticklabels(["100", "1k", "10k"], fontsize=FS_S)
    axl.minorticks_off()
    axl.set_xlim(-0.5, n_fam - 0.5)
    axl.set_xticks([])
    axl.set_ylabel("length\n(bp)", fontsize=FS_S)
    axl.spines[["top", "right"]].set_visible(False)
    # order bar
    axc = fig.add_subplot(gs[1, 0])
    axc.imshow(np.array([[to_rgb(order_color[fam_order[f]]) for f in cols]]), aspect="auto", interpolation="nearest",
               extent=(-0.5, n_fam - 0.5, 0, 1))
    axc.set_xlim(-0.5, n_fam - 0.5)
    axc.set_xticks([]); axc.set_yticks([])
    for sp in axc.spines.values():
        sp.set_visible(False)
    start, bounds = 0, []
    for o in order_seq:
        w = int((fam_order[cols] == o).sum())
        if w >= 3:
            axc.text(start + w / 2 - 0.5, 0.5, o, ha="center", va="center", fontsize=FS_S, color=text_color(order_color[o]))
        start += w
        bounds.append(start - 0.5)
    bounds = bounds[:-1]
    # heatmap blocks, one per strain; copies sorted by the Dim2-dependent change (largest on top)
    norm = TwoSlopeNorm(vmin=-D_VLIM, vcenter=0, vmax=D_VLIM)
    cmap = DIVERGING.copy()
    cmap.set_bad(MISSING_COLOR)
    for r, s in enumerate(STRAIN_ORDER):
        ax = fig.add_subplot(gs[r + 2, 0])
        mat = np.full((H, n_fam), np.nan)
        sub = t[t.strain == s]
        for j, f in enumerate(cols):
            x = sub[sub.family == f].sort_values("delta", ascending=False)   # Dim2-dependent copies on top
            d = x.delta_mut_wt.to_numpy()
            mat[:len(d), j] = np.clip(d, -D_VLIM, D_VLIM)
        im = ax.imshow(np.ma.masked_invalid(mat), cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
        for b in bounds:
            ax.axvline(b, color="black", lw=0.8)
            if r == 0:
                axl.axvline(b, color="#bbbbbb", lw=0.5)
        ax.set_xlim(-0.5, n_fam - 0.5)
        ax.set_yticks([H - 1])
        ax.set_yticklabels([str(H)], fontsize=FS_S)
        ax.set_ylabel(f"{style.strain_label(s)}\n({MUTANT[s]} vs WT)\ncopies", fontsize=FS_S)
        if r < len(STRAIN_ORDER) - 1:
            ax.set_xticks([])
        else:
            ax.set_xticks(range(n_fam))
            ax.set_xticklabels([f"{f.replace(D_FAMILY_PREFIX, '')} {fam_class[f].split('/')[-1]}" for f in cols],
                               rotation=90, fontsize=FS_FAM)
    cb = fig.colorbar(im, cax=fig.add_subplot(gs[2:, 1]), extend="both")
    cb.set_label(f"Δ CpG methylation per copy (mutant − WT, % points; clipped at ±{D_VLIM})", fontsize=FS_M)
    cb.ax.tick_params(labelsize=FS_S)
    handles = [Patch(facecolor=order_color[o], edgecolor="black", linewidth=0.5, label=o) for o in order_seq]
    handles.append(Patch(facecolor=MISSING_COLOR, edgecolor="black", linewidth=0.5, label="no copy"))
    axl.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=FS_S,
               bbox_to_anchor=(0.5, 1.02), handlelength=1.2, columnspacing=1.0)
    return n_fam


def panel_length(fig):
    g = pd.read_csv(src("c_bins"), sep="\t")
    axes = fig.subplots(1, len(STRAIN_ORDER), sharex=True, sharey=True)   # same copy-count axis in all strains
    col_aff, col_not, col_line = style.sig(12), style.GREY_MID, style.sig(12)   # affected bars and % affected line: blue
    for i, (ax, s) in enumerate(zip(axes, STRAIN_ORDER)):
        x = g[g.strain == s].sort_values("lo_bp")
        lin = (x.scale == "linear").all()
        lo = x.lo_bp.to_numpy(float)
        hi = np.where(np.isinf(x.hi_bp.to_numpy(float)), lo + C_BIN_BP, x.hi_bp.to_numpy(float))  # "> max" bin drawn one bin wide
        if not lin:
            lo, hi = np.log10(lo), np.log10(hi)
        ctr, w = (lo + hi) / 2, 0.9 * (hi - lo)
        ax.bar(ctr, x.n - x.n_affected, width=w, color=col_not, label="not Dim2 affected")
        ax.bar(ctr, x.n_affected, width=w, bottom=x.n - x.n_affected, color=col_aff, label="Dim2 affected")
        ax.set_title(wt_label(s), fontsize=FS_M)
        ax.spines[["top"]].set_visible(False)
        ax.tick_params(labelsize=FS_S)
        if lin:
            ax.set_xticks([0, 500, 1000, 2000, C_MAX_BP + C_BIN_BP / 2])
            ax.set_xticklabels(["0", "500", "1k", "2k", f">{C_MAX_BP // 1000}k"])
            ax.set_xlim(0, C_MAX_BP + C_BIN_BP)
            ax.axvline(C_MAX_BP, color="#888888", lw=0.5, ls="--")
            ax.axvline(LEN_MARK, color=style.COL_LINE, lw=0.8, ls="--", zorder=5)
            ax.set_xlabel("TE copy length (bp)", fontsize=FS_M)
        else:
            ax.set_xticks([2, np.log10(300), 3, 4])
            ax.set_xticklabels(["100", "300", "1k", "10k"])
            ax.set_xlim(1.45, 4.5)
            ax.axvline(np.log10(LEN_MARK), color=style.COL_LINE, lw=0.8, ls="--", zorder=5)
            ax.set_xlabel("TE copy length (bp, log)", fontsize=FS_M)
        ax2 = ax.twinx()
        ok = (x.n >= C_MIN_N_BIN).to_numpy()
        ax2.fill_between(ctr[ok], x.ci_lo[ok], x.ci_hi[ok], color=col_line, alpha=0.2, lw=0)
        ax2.plot(ctr[ok], x.pct_affected[ok], color=col_line, lw=1.2, marker="o", ms=2)
        ax2.axhline(80, color=col_line, ls=":", lw=0.7)
        ax2.set_ylim(0, 100)
        ax2.spines[["top"]].set_visible(False)
        ax2.tick_params(labelsize=FS_S, colors=col_line)
        if i == len(STRAIN_ORDER) - 1:
            ax2.set_ylabel("% copies Dim2 affected per bin", color=col_line, fontsize=FS_M)
        else:
            ax2.set_yticklabels([])
    axes[0].set_ylabel("TE copies", fontsize=FS_M)
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    h, l = axes[0].get_legend_handles_labels()
    h.append(Line2D([0], [0], color=col_line, lw=1.2, marker="o", ms=2))
    l.append("% copies Dim2 affected (95% CI)")
    fig.legend(h, l, frameon=False, fontsize=FS_S, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(bottom=0.33, top=0.8, left=0.07, right=0.93, wspace=0.3)


H_TOP, H_C, H_D = 2.65, 1.8, 5.25         # row heights (in) of a|b, c and d; total 9.7 in = 246 mm
W_A = 0.57                                # share of the page width for panel a (rest: b)
PANELS = {"a": (panel_a, (A4_W * W_A, H_TOP)), "b": (panel_b, (A4_W * (1 - W_A), H_TOP)),
          "c": (panel_length, (A4_W, H_C)), "d": (panel_heatmap, (A4_W, H_D))}


def save(fig, name, tight=True):
    """tight=False keeps the exact figure size (full figure: 183 mm wide, Nature Communications double column)."""
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight" if tight else None, **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, size = PANELS[p]
    fig = plt.figure(figsize=size)
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_full():
    fig = plt.figure(figsize=(A4_W, H_TOP + H_C + H_D))
    top, sc, sd = fig.subfigures(3, 1, height_ratios=[H_TOP, H_C, H_D], hspace=0.0)
    sa, sb = top.subfigures(1, 2, width_ratios=[W_A, 1 - W_A], wspace=0.0)
    for sf, fn, lab in ((sa, panel_a, "a"), (sb, panel_b, "b"), (sc, panel_length, "c"), (sd, panel_heatmap, "d")):
        fn(sf)
        sf.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    save(fig, FIG, tight=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANELS), help="draw only this panel from existing source data")
    ap.add_argument("--source-only", action="store_true", help="only rebuild the source data")
    a = ap.parse_args()
    if a.panel:
        draw_panel(a.panel)
        return
    if os.path.isdir(LOCAL_OUT):
        build_source()
    else:
        print(f"{LOCAL_OUT} not found -> using existing source data in {SRC}")
    if a.source_only:
        return
    for p in PANELS:
        draw_panel(p)
    draw_full()


if __name__ == "__main__":
    sys.exit(main())
