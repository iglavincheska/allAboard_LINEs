#!/usr/bin/env python3
"""Supplementary Figure 14 — replicate concordance of the post-evolution IPO323 ChIP-seq

Spearman correlation of log2(ChIP / input) in 5-kb bins between all 12 ChIP samples (4 lines x 3 replicates), one
matrix per mark, the four lines mapped on the IPO323 WT-parent assembly. Replicates of the same line are expected to
correlate more strongly with each other than with the other lines; the panel shows whether that holds and whether any
replicate is an outlier.

  a  H3K4me2      12 x 12 matrix, samples ordered WT parent, WT 18C R3 SC2, +dim2 parent, +dim2 18C R2 SC1
  b  H3K9me3      same
  c  H3K27me3     same
  d  within-line vs between-line correlations per mark (one point per sample pair, median bar)
  e  FRiP per sample and mark (fraction of unique pairs in that sample's own MACS2 peaks; qc/read_table.tsv)

The colour scale starts at the lowest correlation of the figure rather than at 0, because every pair is above 0.8 and
a 0-1 scale would make the matrices look uniform.

Sources  local/out/CHIP/IPO323_postevol_corr.tsv (CHIP_03_postevol_corr.py), from the Euler matrix
         data/08_ChIPseq/FINAL/qc/2wtParent/per_mark_corr/corr_depthnorm_matrix.tsv (chip_corr_norm.py)
         data/08_ChIPseq/FINAL/qc/read_table.tsv (FRiP, unique pairs and peaks per sample)
Two steps, as for the other figures:
  1. source data : -> figures/source_data_renumbered/SuppFig12/SuppFig12_corr.tsv
  2. plots       : -> figures/output_renumbered/SuppFig12{a-d}.pdf/.png and the full figure SuppFig12.pdf/.png (183 mm wide)
Usage:
  python SuppFig12.py               rebuild the source data and draw all panels + the figure
  python SuppFig12.py --panel e     one panel from the existing source data
  python SuppFig12.py --source-only
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
FIGURE_INPUTS_ROOT selects prepared external figure inputs.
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
from matplotlib.colors import LinearSegmentedColormap, Normalize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style  # noqa: E402

FIG = "SuppFig14"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
CHIP = os.path.join(LOCAL_OUT, "CHIP")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", FIG)
OUT = os.path.join(FIGDIR, "output_renumbered")
FILES = {"corr": f"{FIG}_corr.tsv", "frip": f"{FIG}_frip.tsv"}
UPSTREAM = {"corr": "IPO323_postevol_corr.tsv"}
READ_TABLE = f"{FIGURE_INPUTS}/data/08_ChIPseq/FINAL/qc/read_table.tsv"
MODE = "2wtParent"

MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
LINE_ORDER = ["IPO323_WT_parent", "IPO323_WT_18C_R3_SC2", "IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1"]
LINE_LABEL = {"IPO323_WT_parent": "WT parent", "IPO323_WT_18C_R3_SC2": "WT SC2",
              "IPO323_dim2_parent": "+dim2 parent", "IPO323_dim2_18C_R2_SC1": "+dim2 SC1"}
LINE_COL = {"IPO323_WT_parent": style.COL_MINUS, "IPO323_WT_18C_R3_SC2": style.COL_MINUS,
            "IPO323_dim2_parent": style.COL_PLUS, "IPO323_dim2_18C_R2_SC1": style.COL_PLUS}
# low -> high correlation, within the Signac palette
CMAP = LinearSegmentedColormap.from_list("sig_corr", [style.sig(1), style.sig(3), style.sig(5), style.sig(11)])

FS_M, FS_S, FS_XS, FS_PANEL = 7, 6, 5, 8
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2,
                     "ytick.major.size": 2, "legend.frameon": False})
MM = 1 / 25.4
W_PAGE = 183


# ------------------------------------------------------------------------------------------ source data
def source():
    """copy the upstream table into source_data, with the sample order of the figure"""
    p = os.path.join(CHIP, UPSTREAM["corr"])
    if not os.path.exists(p):
        sys.exit(f"missing {p} -- run CHIP_03_postevol_corr.py first")
    d = pd.read_csv(p, sep="\t")
    miss = [m for m in MARKS if m not in set(d.mark)]
    if miss:
        print(f"  marks not in the table: {miss}")
    unknown = (set(d.line_i) | set(d.line_j)) - set(LINE_ORDER)
    if unknown:
        sys.exit(f"unexpected lines in {UPSTREAM['corr']}: {sorted(unknown)}")
    order = {s: (LINE_ORDER.index(l), r) for s, l, r in
             list(zip(d.sample_i, d.line_i, d.rep_i)) + list(zip(d.sample_j, d.line_j, d.rep_j))}
    d["order_i"] = d.sample_i.map(lambda s: order[s])
    d["order_j"] = d.sample_j.map(lambda s: order[s])
    os.makedirs(SRC, exist_ok=True)
    d.to_csv(os.path.join(SRC, FILES["corr"]), sep="\t", index=False, float_format="%.5g")
    print(f"  {len(d)} sample pairs, {d.mark.nunique()} marks -> {os.path.join(SRC, FILES['corr'])}")
    source_frip()
    return d


def source_frip():
    """FRiP, unique pairs and peak count of the 12 ChIP samples (not the inputs)"""
    if not os.path.exists(READ_TABLE):
        if "FIGURE_INPUTS_ROOT" in os.environ:
            raise FileNotFoundError(f"Missing prepared ChIP read table: {READ_TABLE}")
        print(f"  {READ_TABLE} not found -> panel e skipped")
        return None
    r = pd.read_csv(READ_TABLE, sep="\t")
    r = r[(r["mode"] == MODE) & r.mark.isin(MARKS) & r.line.isin(LINE_ORDER)].copy()
    r["k"] = r.line.map(LINE_ORDER.index)
    r = r.sort_values(["mark", "k", "rep"])[["line", "mark", "rep", "pairs_unique_mapq30", "peaks", "FRiP"]]
    os.makedirs(SRC, exist_ok=True)
    r.to_csv(os.path.join(SRC, FILES["frip"]), sep="\t", index=False, float_format="%.5g")
    print(f"  {len(r)} samples -> {os.path.join(SRC, FILES['frip'])}")
    return r


def load_frip():
    p = os.path.join(SRC, FILES["frip"])
    return pd.read_csv(p, sep="\t") if os.path.exists(p) else source_frip()


def load():
    p = os.path.join(SRC, FILES["corr"])
    if not os.path.exists(p):
        return source()
    return pd.read_csv(p, sep="\t")


def samples(d):
    """the 12 samples in the order of the figure"""
    s = pd.concat([d[["sample_i", "line_i", "rep_i"]].rename(columns=lambda c: c[:-2]),
                   d[["sample_j", "line_j", "rep_j"]].rename(columns=lambda c: c[:-2])]).drop_duplicates()
    s["k"] = s.line.map(LINE_ORDER.index)
    return s.sort_values(["k", "rep"]).reset_index(drop=True)


def matrix(d, mark, sm):
    m = pd.DataFrame(np.nan, index=sm["sample"], columns=sm["sample"], dtype=float)
    g = d[d.mark == mark]
    for a, b, r in zip(g.sample_i, g.sample_j, g.spearman_rho):
        if a in m.index and b in m.columns:
            m.at[a, b] = m.at[b, a] = r
    for a in m.index:
        m.at[a, a] = 1.0
    return m


# ------------------------------------------------------------------------------------------ panels
def panel_matrix(ax, d, mark, sm, vmin, vmax, ylabels=True, annotate=True):
    m = matrix(d, mark, sm)
    im = ax.imshow(m.to_numpy(), cmap=CMAP, norm=Normalize(vmin, vmax), origin="upper")
    lab = [f"{LINE_LABEL[l]} {r}" for l, r in zip(sm.line, sm.rep)]
    ax.set_xticks(range(len(lab)))
    ax.set_xticklabels(lab, rotation=90, fontsize=FS_XS)
    ax.set_yticks(range(len(lab)))
    ax.set_yticklabels(lab if ylabels else [], fontsize=FS_XS)
    for t, l in zip(ax.get_xticklabels(), sm.line):
        t.set_color(LINE_COL[l])
    if ylabels:
        for t, l in zip(ax.get_yticklabels(), sm.line):
            t.set_color(LINE_COL[l])
    # lines between the four sample blocks
    for b in np.cumsum(sm.groupby("k", sort=True).size().to_numpy())[:-1] - 0.5:
        ax.axhline(b, color="white", lw=0.8)
        ax.axvline(b, color="white", lw=0.8)
    if annotate:
        mid = (vmin + vmax) / 2
        for i in range(len(lab)):
            for j in range(len(lab)):
                v = m.iat[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f"{v:.2f}".lstrip("0"), ha="center", va="center", fontsize=4,
                            color="white" if v > mid else "#333333")
    ax.set_title(mark, fontsize=FS_PANEL, pad=3)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    return im


def panel_within_between(ax, d):
    """one point per sample pair, within-line vs between-line, per mark"""
    rng = np.random.default_rng(1)
    for i, mark in enumerate(MARKS):
        g = d[(d.mark == mark) & (d.sample_i != d.sample_j)]
        for j, (same, col) in enumerate(((True, style.sig(11)), (False, style.sig(3)))):
            v = g[g.same_line == same].spearman_rho.to_numpy()
            x = i + (j - 0.5) * 0.42
            ax.scatter(x + rng.uniform(-0.07, 0.07, len(v)), v, s=3, color=col, alpha=0.6,
                       linewidths=0, zorder=2)
            ax.plot([x - 0.14, x + 0.14], [np.median(v)] * 2, color="black", lw=1.0, zorder=3)
            ax.text(x, 1.0, f"{np.median(v):.3f}", ha="center", va="bottom", fontsize=FS_XS,
                    transform=ax.get_xaxis_transform())
    ax.set_xticks(range(len(MARKS)))
    ax.set_xticklabels(MARKS, fontsize=FS_S)
    ax.set_ylabel("Spearman \u03c1 (5-kb bins)", fontsize=FS_S)
    ax.set_xlim(-0.5, len(MARKS) - 0.5)
    ax.tick_params(labelsize=FS_S)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, color=style.sig(11), label="within line"),
                       Line2D([], [], marker="o", ls="", ms=3, color=style.sig(3), label="between lines")],
              fontsize=FS_S, loc="lower right", handletextpad=0.3)


def panel_frip(ax, r):
    """FRiP per sample: within each mark, the four lines side by side, one point per replicate"""
    if r is None or r.empty:
        ax.text(0.5, 0.5, "read_table.tsv not found", ha="center", va="center", fontsize=FS_S,
                transform=ax.transAxes)
        ax.set_axis_off()
        return
    rng = np.random.default_rng(1)
    for i, mark in enumerate(MARKS):
        for j, ln in enumerate(LINE_ORDER):
            v = r[(r.mark == mark) & (r.line == ln)].FRiP.to_numpy()
            if not len(v):
                continue
            x = i + (j - 1.5) * 0.21
            evolved = "parent" not in ln
            ax.scatter(x + rng.uniform(-0.04, 0.04, len(v)), v, s=7, zorder=2, linewidths=0.6,
                       facecolors="none" if evolved else LINE_COL[ln], edgecolors=LINE_COL[ln])
            ax.plot([x - 0.08, x + 0.08], [np.median(v)] * 2, color="black", lw=0.8, zorder=3)
    ax.set_xticks(range(len(MARKS)))
    ax.set_xticklabels(MARKS, fontsize=FS_S)
    ax.set_ylabel("FRiP", fontsize=FS_S)
    ax.set_xlim(-0.5, len(MARKS) - 0.5)
    ax.set_ylim(0, 1)
    ax.tick_params(labelsize=FS_S)
    ax.spines[["top", "right"]].set_visible(False)
    h = [Line2D([], [], marker="o", ls="", ms=3.2, mfc=style.COL_MINUS, mec=style.COL_MINUS, label="WT parent"),
         Line2D([], [], marker="o", ls="", ms=3.2, mfc="none", mec=style.COL_MINUS, label="WT SC2"),
         Line2D([], [], marker="o", ls="", ms=3.2, mfc=style.COL_PLUS, mec=style.COL_PLUS, label="+dim2 parent"),
         Line2D([], [], marker="o", ls="", ms=3.2, mfc="none", mec=style.COL_PLUS, label="+dim2 SC1")]
    ax.legend(handles=h, fontsize=FS_XS, loc="lower right", handletextpad=0.3, ncol=2, columnspacing=0.8)


# ------------------------------------------------------------------------------------------ figure
def draw(d, panel=None):
    os.makedirs(OUT, exist_ok=True)
    sm = samples(d)
    off = d[d.sample_i != d.sample_j].spearman_rho
    vmin, vmax = np.floor(off.min() * 50) / 50, 1.0
    if panel in list("abc"):
        mark = MARKS["abc".index(panel)]
        fig, ax = plt.subplots(figsize=(70 * MM, 70 * MM))
        panel_matrix(ax, d, mark, sm, vmin, vmax)
        save(fig, f"{FIG}{panel}")
        return
    if panel == "d":
        fig, ax = plt.subplots(figsize=(80 * MM, 55 * MM))
        panel_within_between(ax, d)
        save(fig, f"{FIG}d")
        return
    if panel == "e":
        fig, ax = plt.subplots(figsize=(80 * MM, 55 * MM))
        panel_frip(ax, load_frip())
        save(fig, f"{FIG}e")
        return

    fig = plt.figure(figsize=(W_PAGE * MM, 125 * MM))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.35, 1], hspace=0.62, wspace=1.1,
                          left=0.085, right=0.965, top=0.93, bottom=0.08)
    for i, mark in enumerate(MARKS):
        ax = fig.add_subplot(gs[0, 2 * i:2 * i + 2])
        panel_matrix(ax, d, mark, sm, vmin, vmax, ylabels=(i == 0))
        fig.text(0.085 + i * 0.295, 0.965, "abc"[i], fontsize=FS_PANEL + 1, fontweight="bold")
    cax = fig.add_axes([0.40, 0.425, 0.20, 0.012])      # centred in the gap between the rows
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=Normalize(vmin, vmax), cmap=CMAP), cax=cax,
                      orientation="horizontal")
    cb.set_label("Spearman ρ", fontsize=FS_S, labelpad=2)
    cb.ax.tick_params(labelsize=FS_XS, length=2)
    ax = fig.add_subplot(gs[1, 0:3])
    panel_within_between(ax, d)
    fig.text(0.085, 0.37, "d", fontsize=FS_PANEL + 1, fontweight="bold")
    ax = fig.add_subplot(gs[1, 3:6])
    panel_frip(ax, load_frip())
    fig.text(0.545, 0.37, "e", fontsize=FS_PANEL + 1, fontweight="bold")
    save(fig, FIG)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=400, bbox_inches="tight")
    plt.close(fig)
    print(f"  -> {os.path.join(OUT, name)}.pdf/.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", choices=list("abcde"))
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    # Regenerate from upstream when it is there, otherwise read the
    # archived tables: load() already falls back to source() itself, so
    # this is what lets the figure build from the release archive alone.
    _up = os.path.join(CHIP, UPSTREAM["corr"])
    d = source() if (not a.panel and os.path.exists(_up)) else load()
    if a.source_only:
        return
    draw(d, a.panel)
    g = d[d.sample_i != d.sample_j]
    for mark in MARKS:
        x = g[g.mark == mark]
        w, b = x[x.same_line].spearman_rho, x[~x.same_line].spearman_rho
        print(f"  {mark}: within line {w.min():.3f}-{w.max():.3f} (median {w.median():.3f}), "
              f"between lines {b.min():.3f}-{b.max():.3f} (median {b.median():.3f})")
    r = load_frip()
    if r is not None and not r.empty:
        for mark in MARKS:
            v = r[r.mark == mark].FRiP
            print(f"  {mark}: FRiP {v.min():.3f}-{v.max():.3f} (median {v.median():.3f})")


if __name__ == "__main__":
    main()
