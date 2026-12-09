#!/usr/bin/env python3
"""Supplementary Figure 10 — phenotypes of the IPO323 lines evolved at 18 °C, relative to their parent

All values are log2(evolved / parent of the same genotype), on the same y axis in every panel; WT = -dim2 (blue), +dim2 (yellow); circle = T27
population, triangle = single colony; filled diamond = mean ± SE of the populations, open diamond = mean ± SE of
the single colonies.
Stats, separately for populations and single colonies (n = 3 lines per genotype, 2 where a value is missing):
  WT vs +dim2        Welch t-test per measure x sample type, BH separately over the six tests in panels a-c
                     and the 14 tests in panel d; q above each measure ("pop q = ..", "SC q = ..")
  evolved vs parent  one-sample t-test of the log2 ratio against 0 (BH over its 40 tests): in the stats table only,
                     not drawn Single colonies are not independent of the
  population of the same replicate, and n = 3 gives little power: read the stars as descriptive.
  -> source_data_renumbered/SuppFig10/SuppFig10_stats.tsv

Row 1 — growth at 18 °C (the evolution temperature)
  a  eAUC in GPL at 18 °C          spore-density eAUC 0-144 hpi, line / parent of the same batch (PHENO_01)
  b  carrying capacity K            logistic fit to the spore-density curve (batch B5, GPL 18 °C): K evolved / K parent
  c  doubling speed                 doubling time parent / doubling time evolved (> 0 = divides faster)
Row 2 — one panel, WT and +dim2 within each measure
  d  eAUC at 28 °C, with H2O2, with KCl (same assay as a); EC50 bixafen, propiconazole (evolved / parent EC50,
     > 0 = more tolerant); in planta necrosis and pycnidia (leaf / parent mean of the same batch, mean over leaves)

Sources  FINAL/local/out/PHENO/ (PHENO_01_phenotypes.py; every value and test is computed there):
  PHENO_per_line.tsv              per line x measure: ratio evolved / parent, log2 ratio, use (False = flagged:
                                  failed growth / calibration, no plateau for K (WT R2 SC1), missing value)
  PHENO_growth_kinetics_18C.tsv   per line and parent: K, r, doubling time, fit R2
  PHENO_stats.tsv                 Welch WT vs +dim2 and one-sample t-tests, BH
Two steps, as for the other figures:
  1. source data : -> figures/source_data_renumbered/SuppFig10/SuppFig10_{per_line,growth_kinetics,stats}.tsv
  2. plots       : -> figures/output_renumbered/SuppFig10{a-d}.pdf/.png and the full figure SuppFig10.pdf/.png (183 mm wide)
Usage:
  python SuppFig10.py               rebuild source data (if local/out/PHENO exists) and draw all panels + figure
  python SuppFig10.py --panel b     one panel from the existing source data
  python SuppFig10.py --source-only
WP2 root can be overridden with WP2_ROOT.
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

FIG = "SuppFig11"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "PHENO")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", FIG)
OUT = os.path.join(FIGDIR, "output_renumbered")
FILES = {"lines": "SuppFig10_per_line.tsv", "kin": "SuppFig10_growth_kinetics.tsv", "stats": "SuppFig10_stats.tsv"}
IN_FILES = {"lines": "PHENO_per_line.tsv", "kin": "PHENO_growth_kinetics_18C.tsv", "stats": "PHENO_stats.tsv"}

FS_M, FS_S, FS_XS, FS_PANEL = 7, 6, 5, 8
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
                     "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
GENOS = ["WT", "+dim2"]
GENO_COL = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}      # IPO323: WT = -dim2, mutant = +dim2
MARK = {"pop": "o", "SC": "^"}
# panel -> (source, measure in PHENO_per_line, title, y label)
PANEL_DEF = {
    "a": ("lines", "eAUC_18C", "growth at 18 °C (eAUC)", "log$_2$(eAUC evolved / parent)"),
    "b": ("lines", "K", "carrying capacity", "log$_2$(K evolved / parent)"),
    "c": ("lines", "doubling_speed", "doubling speed",
          "log$_2$(doubling time parent / evolved)"),
}
STRESSES = [("eAUC_28C", "eAUC\n28 °C"), ("eAUC_H2O2", "eAUC\nH$_2$O$_2$"), ("eAUC_KCl", "eAUC\nKCl"),
            ("EC50_bixafen", "EC$_{50}$\nbixafen"), ("EC50_propiconazole", "EC$_{50}$\npropiconazole"),
            ("necrosis", "in planta\nnecrosis"), ("pycnidia", "in planta\npycnidia")]   # panel d


def src(key):
    return os.path.join(SRC, FILES[key])


# =====================================================================================================
# 1. source data
# =====================================================================================================
def build_source():
    """copy the PHENO_01 outputs (no statistic is computed here)"""
    import shutil
    os.makedirs(SRC, exist_ok=True)
    for k, f in IN_FILES.items():
        shutil.copy(os.path.join(IN, f), src(k))
    print(f"Source data -> {SRC}")


def panel_values(p, env=None):
    meas = PANEL_DEF[p][1] if env is None else env
    d = pd.read_csv(src("lines"), sep="\t")
    d = d[(d.measure == meas) & d.use.astype(bool)].rename(columns={"log2_ratio": "y"})
    return d[["geno", "stype", "rep", "y"]].dropna()


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def stat(key, test, st, g=None):
    S = pd.read_csv(src("stats"), sep="\t")
    m = (S.measure == key) & (S.test == test) & (S.sample_type == st)
    if g is not None:
        m &= S.genotype == g
    return S.loc[m, "q_BH"].iloc[0] if m.any() else np.nan


# =====================================================================================================
# 2. panels
# =====================================================================================================
def strip(ax, d, x0, rng, key, ylim):
    """WT and +dim2 of one measure at x0, x0 + 1: populations (left) and single colonies (right), each with its
    mean ± SE (filled / open diamond); WT vs +dim2 q per sample type above."""
    top = ylim[1] if ylim is not None else d.y.max()
    for i, g in enumerate(GENOS):
        for st, dx, mdx in (("pop", -0.14, -0.33), ("SC", 0.16, 0.35)):
            v = d[(d.geno == g) & (d.stype == st)]
            ax.scatter(x0 + i + dx + rng.uniform(-0.04, 0.04, len(v)), v.y, marker=MARK[st],
                       s=16 if st == "pop" else 15, color=GENO_COL[g], edgecolor="black", lw=0.4, zorder=3)
            if len(v) > 1:
                ax.errorbar(x0 + i + mdx, v.y.mean(), yerr=v.y.std(ddof=1) / np.sqrt(len(v)), fmt="D", ms=3.5,
                            mfc=GENO_COL[g] if st == "pop" else "white", mec=GENO_COL[g] if st == "SC" else "black",
                            mew=0.8 if st == "SC" else 0.5, ecolor="black", elinewidth=0.6, capsize=1.5, zorder=4)
    lines = [f"{lab} q = {stat(key, 'WT vs +dim2', st):.2g}" for st, lab in (("pop", "pop"), ("SC", "SC"))
             if np.isfinite(stat(key, "WT vs +dim2", st))]
    ax.text(x0 + 0.5, top - 0.05, "\n".join(lines), ha="center", va="top", fontsize=FS_XS, linespacing=1.1)


def common_ylim():
    """one y range for every panel (all log2 ratios), with 8 % padding."""
    v = pd.concat([panel_values(p).y for p in PANEL_DEF] + [panel_values(None, e).y for e, _ in STRESSES])
    pad = 0.08 * (v.max() - v.min())
    return min(v.min(), 0) - pad, max(v.max(), 0) + 0.25 * (v.max() - v.min())   # headroom for stars and q


def draw_stresses(ax, ylim=None):
    rng = np.random.default_rng(0)
    step = len(GENOS) + 0.8
    for k, (env, lab) in enumerate(STRESSES):
        x0 = k * step
        strip(ax, panel_values(None, env), x0, rng, env, ylim)
        ax.annotate(lab, xy=(x0 + 0.5, 0), xycoords=("data", "axes fraction"), xytext=(0, -16),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_S, linespacing=1.0)
        if k:
            ax.axvline(x0 - step / 2 + 0.5, color="#e6e6e6", lw=0.6, zorder=0)
    ax.axhline(0, color="grey", ls="--", lw=0.6, zorder=1)
    ax.set_xticks([k * step + i for k in range(len(STRESSES)) for i in range(len(GENOS))])
    ax.set_xticklabels(GENOS * len(STRESSES), fontsize=FS_S)
    ax.set_xlim(-0.6, (len(STRESSES) - 1) * step + len(GENOS) - 0.4)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_ylabel("log$_2$(evolved / parent)", fontsize=FS_S)
    ax.set_title("other conditions, fungicide tolerance and virulence", fontsize=FS_M, loc="left", pad=3)
    ax.tick_params(labelsize=FS_S)


def draw(ax, p, ylim=None):
    if p == "d":
        return draw_stresses(ax, ylim)
    d = panel_values(p)
    strip(ax, d, 0, np.random.default_rng(0), PANEL_DEF[p][1], ylim)
    ax.axhline(0, color="grey", ls="--", lw=0.6, zorder=1)
    ax.set_xticks(range(len(GENOS)))
    ax.set_xticklabels(GENOS, fontsize=FS_S)
    ax.set_xlim(-0.6, len(GENOS) - 0.4)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_ylabel(PANEL_DEF[p][3], fontsize=FS_S)
    ax.set_title(PANEL_DEF[p][2], fontsize=FS_M, loc="left", pad=3)
    ax.tick_params(labelsize=FS_S)


def legend_handles():
    return [Line2D([], [], ls="", marker="s", color=GENO_COL[g], mec="black", mew=0.4, ms=4, label=g) for g in GENOS] + \
           [Line2D([], [], ls="", marker="o", mfc="white", mec="black", mew=0.5, ms=4, label="population (T27)"),
            Line2D([], [], ls="", marker="^", mfc="white", mec="black", mew=0.5, ms=4, label="single colony"),
            Line2D([], [], ls="", marker="D", mfc="grey", mec="black", mew=0.5, ms=4,
                   label="mean ± SE (populations)"),
            Line2D([], [], ls="", marker="D", mfc="white", mec="grey", mew=0.8, ms=4,
                   label="mean ± SE (single colonies)")]


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight", **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fig, ax = plt.subplots(figsize=((183 if p == "d" else 55) * MM, 45 * MM))
    draw(ax, p, common_ylim())
    save(fig, f"{FIG}{p}")


def draw_full():
    fig = plt.figure(figsize=(183 * MM, 115 * MM))
    gs = fig.add_gridspec(2, 3, hspace=0.65, wspace=0.55)
    axes = {"a": fig.add_subplot(gs[0, 0]), "b": fig.add_subplot(gs[0, 1]), "c": fig.add_subplot(gs[0, 2]),
            "d": fig.add_subplot(gs[1, :])}
    yl = common_ylim()                                              # same y axis in every panel
    for p, ax in axes.items():
        draw(ax, p, yl)
        ax.text(-0.32 if p != "d" else -0.095, 1.12, p, transform=ax.transAxes, fontsize=FS_PANEL, fontweight="bold",
                va="top")
    fig.legend(handles=legend_handles(), loc="upper center", ncol=6, frameon=False, fontsize=FS_S,
               bbox_to_anchor=(0.5, 0.99))
    save(fig, FIG)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANEL_DEF) + ["d"])
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    if a.panel:
        draw_panel(a.panel)
        return
    if os.path.isdir(IN):
        build_source()
    else:
        print(f"{IN} not found -> using existing source data in {SRC}")
    if a.source_only:
        return
    for p in list(PANEL_DEF) + ["d"]:
        draw_panel(p)
    draw_full()


if __name__ == "__main__":
    sys.exit(main())