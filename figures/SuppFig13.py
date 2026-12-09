#!/usr/bin/env python3
"""Supplementary Figure 13 — RNA-seq QC of the IPO323 samples

  a  PCA of TE-copy expression, all TE copies with >= 10 reads over the 12 samples (DESeq2 variance-stabilised counts,
     size factors from all features)
  b  as a, all genes with >= 10 reads over the 12 samples (reference for the TE PCA)
  c  fraction of the TElocal counts assigned to TE copies, per sample (bar = mean of 3 replicates, dots = replicates)
Samples: IPO323 WT and +dim2 parents and the evolved single colonies WT 18C R3 SC2 and +dim2 18C R2 SC1 (3 replicates
each, all mapped to the IPO323 WT parent reference). Colour = genotype, filled = parent, open = evolved.

Steps:
  1. source data : FINAL/local/out/RNA/IPO323_QC_* -> figures/source_data_renumbered/SuppFig11/SuppFig11<panel>_*.tsv
  2. plots       : panels -> figures/output_renumbered/SuppFig11<panel>.pdf/.png and the page -> SuppFig11.pdf/.png
Usage:  python SuppFig11.py  |  python SuppFig11.py --panel a  |  python SuppFig11.py --source-only
Upstream: RNA_04_QC_PCA_IPO323.R.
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
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style

FIG = "SuppFig13"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
RNA = os.path.join(LOCAL_OUT, "RNA")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", FIG)
OUT = os.path.join(FIGDIR, "output_renumbered")

FS_L, FS_M, FS_S, FS_XS, FS_PANEL = 7, 7, 6, 5, 8
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.labelsize": FS_S, "ytick.labelsize": FS_S, "axes.labelsize": FS_M, "legend.fontsize": FS_S})
MM = 1 / 25.4

PAGE_W = 183
ROW_H = 62
W_PCA = 62                                    # width of a and b; c = the rest
COL = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
LINES = [("IPO323_WT_parent", "WT parent"), ("IPO323_dim2_parent", "+dim2 parent"),
         ("IPO323_WT_18C_R3_SC2", "WT evolved (R3 SC2)"), ("IPO323_dim2_18C_R2_SC1", "+dim2 evolved (R2 SC1)")]
LAB = dict(LINES)

FILES = {"pca": "SuppFig11ab_PCA.tsv", "frac": "SuppFig11c_TE_fraction.tsv"}


def src(k):
    return os.path.join(SRC, FILES[k])


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in (("pca", "IPO323_QC_PCA.tsv"), ("frac", "IPO323_QC_TE_fraction.tsv")):
        p = os.path.join(RNA, f)
        if os.path.exists(p):
            pd.read_csv(p, sep="\t").to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run RNA_04_QC_PCA_IPO323.R)")
    print(f"Source data -> {SRC}")


def _missing(fig, k):
    fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def _style(row):
    c = COL[row.genotype]
    return {"facecolor": c if row.stage == "parent" else "white", "edgecolor": c}


def _pca(fig, which, legend):
    if not os.path.exists(src("pca")):
        return _missing(fig, "pca")
    d = pd.read_csv(src("pca"), sep="\t")
    s = d[d.set == which]
    if not len(s):
        return _missing(fig, "pca")
    ax = fig.add_axes([0.2, 0.17, 0.75, 0.68])
    for _, r in s.iterrows():
        st = _style(r)
        ax.scatter(r.PC1, r.PC2, s=16, marker="o", facecolor=st["facecolor"], edgecolor=st["edgecolor"], lw=0.8,
                   zorder=3)
    ax.set_xlabel(f"PC1 ({s.var_PC1.iloc[0]:.1f} %)")
    ax.set_ylabel(f"PC2 ({s.var_PC2.iloc[0]:.1f} %)")
    for f, lim in ((ax.set_xlim, ax.get_xlim()), (ax.set_ylim, ax.get_ylim())):
        pad = 0.12 * (lim[1] - lim[0])
        f(lim[0] - pad, lim[1] + pad)
    ax.set_title(f"{which} (n = {int(s.n_features.iloc[0])})", fontsize=FS_S, pad=3)
    ax.spines[["top", "right"]].set_visible(False)
    if legend:
        h = []
        for line, lab in LINES:
            r = s[s.line == line]
            if not len(r):
                continue
            st = _style(r.iloc[0])
            h.append(Line2D([], [], ls="", marker="o", ms=4, mfc=st["facecolor"], mec=st["edgecolor"], mew=0.8,
                            label=lab))
        ax.legend(handles=h, loc="best", frameon=False, fontsize=FS_XS, handletextpad=0.2, borderaxespad=0.2)


def panel_a(fig):
    _pca(fig, "all TEs", legend=True)


def panel_b(fig):
    _pca(fig, "all genes", legend=False)


def panel_c(fig):
    if not os.path.exists(src("frac")):
        return _missing(fig, "frac")
    d = pd.read_csv(src("frac"), sep="\t")
    ax = fig.add_axes([0.16, 0.3, 0.8, 0.55])
    rng = np.random.default_rng(3)
    order = [l for l, _ in LINES if l in set(d.line)]
    for i, line in enumerate(order):
        x = d[d.line == line]
        st = _style(x.iloc[0])
        v = 100 * x.TE_fraction.to_numpy()
        ax.bar(i, v.mean(), 0.65, color=st["facecolor"], edgecolor=st["edgecolor"], lw=0.8)
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=5, color="black", lw=0, zorder=3)
        ax.annotate(f"{v.mean():.2f}", (i, v.max()), xytext=(0, 3), textcoords="offset points", ha="center",
                    va="bottom", fontsize=FS_XS)
    ax.set_xticks(range(len(order)), [LAB[l].replace(" (", "\n(") for l in order], fontsize=FS_XS)
    ax.set_ylabel("TE copies (% of counts)")
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("TElocal counts assigned to TE copies", fontsize=FS_S, pad=3)


PANELS = {"a": (panel_a, (W_PCA, ROW_H)), "b": (panel_b, (W_PCA, ROW_H)), "c": (panel_c, (PAGE_W - 2 * W_PCA, ROW_H))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, (w, h) = PANELS[p]
    fig = plt.figure(figsize=(w * MM, h * MM))
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_page():
    fig = plt.figure(figsize=(PAGE_W * MM, ROW_H * MM))
    labs = list(PANELS)
    subs = fig.subfigures(1, len(labs), width_ratios=[PANELS[l][1][0] for l in labs], wspace=0.0)
    for sfig, lab in zip(subs, labs):
        PANELS[lab][0](sfig)
        sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    save(fig, FIG)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANELS))
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    if a.panel:
        draw_panel(a.panel)
        return
    if os.path.isdir(LOCAL_OUT):
        build_source()
    if a.source_only:
        return
    for p in PANELS:
        draw_panel(p)
    draw_page()


if __name__ == "__main__":
    sys.exit(main())
