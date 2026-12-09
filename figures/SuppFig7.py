#!/usr/bin/env python3
"""Supplementary Figure 6 — where the new TE insertions of IPO323 WT land (regioneR permutation tests)

All permutation tests are run in R with regioneR (local/INS_01_regioneR_IPO323.R): insertions (1-bp sites) placed at
random uniformly over the genome ("genome") or over TE bp ("TE"), N permutations per universe; histograms = the
permuted values with a black normal-density outline, dashed line = Ev perm (mean of the permutations), green line =
Ev obs, arrow = distance Ev perm -> Ev obs; optional red dotted alpha = 0.05 limit (SHOW_ALPHA; normal
approximation, one-sided in the direction of the regioneR alternative); P = regioneR permutation P, z = z-score.
  a  insertions per chromosome: observed (bars) vs expected from the genome / TE-bp permutations (diamonds = mean,
     line = 2.5-97.5 %)
  b  insertions on accessory chromosomes, random over the genome
  c  insertions on accessory chromosomes, random over TE bp
  d  insertions in TEs (genome)            e  in genes (genome)            f  intergenic (genome)
  g  in H3K4me2 peaks   h  in H3K9me3 peaks   i  in H3K27me3 peaks  (WT-parent MACS2 consensus peaks, >= 2/3
     replicates; genome and TE-bp universes)
  j  TE class of the TE at the site: observed (bars) vs random TE bp (diamond = mean, line = 2.5-97.5 %)
  k  TE families hit vs their share of TE bp (binomial; families with >= K_MIN_OBS insertions or BH < 0.05)
  l  Kimura distance of the TE at the site vs random TE bp positions (jitter; median and IQR; Wilcoxon rank sum;
     L_SHOW_RANDOM random positions drawn)

Steps:
  1. source data : FINAL/local/out/INS/* -> figures/source_data_renumbered/SuppFig6/SuppFig6_*.tsv
  2. plots       : panels -> figures/output_renumbered/SuppFig6<panel>.pdf/.png and the page -> SuppFig6.pdf/.png
Usage:  python SuppFig6.py  |  python SuppFig6.py --panel a  |  python SuppFig6.py --source-only
Upstream: TE_01_SV_TE.py (insertions), INS_01_regioneR_IPO323.R.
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
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style
from figure_helpers import clean_axes as _clean

FIG = "SuppFig7"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "INS")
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
ROW_H = {"ac": 52, "df": 46, "gi": 52, "jl": 58}
W_A = 110                                      # width of a; b, c share the rest of the row
A_DIAMOND_OFFSET = 0.2                         # a: x offset of the two expected diamonds from the bar centre
A_DIAMOND_SIZE = 9
COL_OBS = style.sig(14)                        # observed (Ev obs), bright green (colour-blind check: distinct from grey, blue, red)
L_SHOW_RANDOM = 1000                           # l: random TE positions drawn (subsample; the test uses all)
COL_ALPHA = style.sig(4)                       # alpha limit of the permutation tests (red)
PERM_ALPHA = 0.05
SHOW_ALPHA = False                             # draw the alpha = PERM_ALPHA limit (red dotted) in the histograms
FS_P = 6                                       # font size of the test statistics / P values
COL_GENOME = "#b0b0b0"                         # random over the genome, light grey
COL_TE = style.sig(12)                         # random over TE bp, dark blue
K_MIN_OBS = 3                                  # k: families shown if >= this many insertions or BH < 0.05
K_MAX = 15                                     # k: at most this many families

FILES = {"tests": "SuppFig6_permtests.tsv", "perm": "SuppFig6_permuted.tsv.gz", "chrom": "SuppFig6a_chromosomes.tsv",
         "classes": "SuppFig6j_TE_classes.tsv", "fam": "SuppFig6k_TE_families.tsv", "kim": "SuppFig6l_kimura.tsv",
         "sites": "SuppFig6_sites.tsv"}
UPSTREAM = {"tests": "INS_permtests.tsv", "perm": "INS_permuted.tsv.gz", "chrom": "INS_chromosomes.tsv",
            "classes": "INS_TE_classes.tsv", "fam": "INS_TE_families.tsv", "kim": "INS_kimura.tsv",
            "sites": "INS_sites.tsv"}


def src(k):
    return os.path.join(SRC, FILES[k])


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in UPSTREAM.items():
        p = os.path.join(IN, f)
        if os.path.exists(p):
            pd.read_csv(p, sep="\t").to_csv(src(k), sep="\t", index=False, float_format="%.6g")
        else:
            print(f"  WARNING: {p} not found (run INS_01_regioneR_IPO323.R)")
    print(f"Source data -> {SRC}")


def _missing(fig, k):
    fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def _ok(fig, *ks):
    for k in ks:
        if not os.path.exists(src(k)):
            _missing(fig, k)
            return False
    return True


def _p(p):
    return f"P = {p:.2g}" if p >= 1e-3 else f"P = {p:.0e}"


_CACHE = {}


def _data():
    if "t" not in _CACHE:
        _CACHE["t"] = pd.read_csv(src("tests"), sep="\t")
        _CACHE["p"] = pd.read_csv(src("perm"), sep="\t")
    return _CACHE["t"], _CACHE["p"]


def _hist(ax, universe, test, col, label=None, alpha=0.55):
    """permuted values: histogram + black normal-density outline (scaled to counts), Ev perm (dashed black) and the
    alpha = PERM_ALPHA limit (red, one-sided in the direction of the regioneR alternative)."""
    t, p = _data()
    v = p[(p.universe == universe) & (p.test == test)].value.to_numpy()
    r = t[(t.universe == universe) & (t.test == test)]
    if not len(v) or not len(r):
        return None
    r = r.iloc[0]
    lo, hi = min(v.min(), r.observed), max(v.max(), r.observed)
    step = max(1, np.ceil((hi - lo) / 40))
    bins = np.arange(np.floor(lo) - 0.5, np.ceil(hi) + 1.5, step)
    ax.hist(v, bins=bins, color=col, alpha=alpha, lw=0, label=label)
    m, sd = v.mean(), v.std(ddof=1)
    if sd > 0:
        xs = np.linspace(bins[0], bins[-1], 400)
        ax.plot(xs, stats.norm.pdf(xs, m, sd) * len(v) * step, color="black", lw=0.8)
        if SHOW_ALPHA:
            z = stats.norm.ppf(1 - PERM_ALPHA)
            lim = m - z * sd if str(r.alternative) == "less" else m + z * sd
            ax.axvline(lim, color=COL_ALPHA, lw=0.9, ls=":")
    ax.axvline(m, color="black", lw=0.9, ls="--")
    return r


def _perm_panel(fig, test, title, universes=("genome",), xlabel="insertions"):
    if not _ok(fig, "tests", "perm"):
        return
    ax = fig.add_axes([0.22, 0.27, 0.72, 0.4])                 # bottom room for the line legend (g-i row)
    rows = []
    for u in universes:
        r = _hist(ax, u, test, COL_GENOME if u == "genome" else COL_TE,
                  label="random: genome" if u == "genome" else "random: TE bp")
        if r is not None:
            rows.append((u, r))
    if not rows:
        return _missing(fig, "tests")
    obs = rows[0][1].observed
    ax.axvline(obs, color=COL_OBS, lw=1.3)
    ymax = ax.get_ylim()[1]
    for k, (u, r) in enumerate(rows):                           # distance Ev perm -> Ev obs
        y = ymax * (0.55 - 0.15 * k)
        ax.annotate("", xy=(obs, y), xytext=(r.perm_mean, y),
                    arrowprops={"arrowstyle": "<->", "color": "black", "lw": 0.6, "shrinkA": 0, "shrinkB": 0})
        ax.plot([r.perm_mean], [y], "o", ms=2.2, color="black")
    ax.text(obs, 1.0, f"Ev obs {obs:g}", color=COL_OBS, fontsize=FS_XS, ha="center", va="bottom",
            transform=ax.get_xaxis_transform())
    sep = ", " if len(universes) > 1 else "\n"
    txt = "\n".join(f"{'genome' if u == 'genome' else 'TE bp'}: Ev perm {r.perm_mean:.0f}, z = {r.z:.1f}{sep}"
                     f"{_p(r.P)}" for u, r in rows)
    fig.text(0.58, 0.97, title, fontsize=FS_S, va="top", ha="center")
    fig.text(0.22, 0.97 - 0.075 * (title.count("\n") + 1), txt, fontsize=FS_P, va="top", ha="left",
             color="#222222")
    ax.set_xlabel(xlabel, fontsize=FS_S)
    ax.set_ylabel("permutations", fontsize=FS_S)
    if len(universes) > 1:
        ax.legend(frameon=False, fontsize=FS_XS, loc="upper right", handlelength=0.8, borderaxespad=0)
    _clean(ax)


def _perm_legend(fig):
    """legend of the permutation-panel lines (once per page / panel row)."""
    h = [Line2D([], [], color="black", lw=0.8, label="normal fit"),
         Line2D([], [], color="black", lw=0.9, ls="--", label="Ev perm (mean)"),
         Line2D([], [], color=COL_OBS, lw=1.3, label="Ev obs"),
         Line2D([], [], color=COL_ALPHA, lw=0.9, ls=":", label=f"α = {PERM_ALPHA:g}")][:4 if SHOW_ALPHA else 3]
    fig.legend(handles=h, loc="lower center", ncol=len(h), frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0),
               handlelength=1.6)


def panel_a(fig):
    if not _ok(fig, "chrom"):
        return
    c = pd.read_csv(src("chrom"), sep="\t")
    c["n"] = c.chrom.str.extract(r"^(\d+)")[0].astype(int)
    c = c.sort_values("n").reset_index(drop=True)
    ax = fig.add_axes([0.08, 0.27, 0.9, 0.55])
    x = np.arange(len(c))
    ax.bar(x, c.observed, 0.7, color=COL_OBS, lw=0, alpha=0.85, label="observed")
    for k, (col, lab, e, lo, hi) in enumerate(((COL_GENOME, "expected: genome", "expected_genome", "genome_q025",
                                                "genome_q975"),
                                               (COL_TE, "expected: TE bp", "expected_TE", "TE_q025", "TE_q975"))):
        xs = x + (k - 0.5) * A_DIAMOND_OFFSET                     # diamonds side by side over the bar
        ax.vlines(xs, c[lo], c[hi], color=col, lw=0.7, zorder=3)
        ax.scatter(xs, c[e], marker="D", s=A_DIAMOND_SIZE, color=col, edgecolor="black", lw=0.3, zorder=4,
                   label=lab + " (2.5–97.5 %)")
    for i, r in c.iterrows():                                   # BH-significant chromosomes
        s = "*" if r.P_genome_BH < 0.05 else ""
        s2 = "†" if r.P_TE_BH < 0.05 else ""
        if s or s2:
            ax.text(i, max(r.observed, r.genome_q975, r.TE_q975) + 0.5, s + s2, ha="center", va="bottom",
                    fontsize=FS_XS)
    acc = c.index[c.accessory.astype(str).eq("True")]
    if len(acc):
        ax.axvspan(acc.min() - 0.5, acc.max() + 0.5, color="#f2f2f2", zorder=0)
        ax.text((acc.min() + acc.max()) / 2, 0.97, "accessory chromosomes", ha="center", va="top", fontsize=FS_XS,
                transform=ax.get_xaxis_transform(), color="#555555")
    ax.set_xticks(x, c.n.astype(str), fontsize=FS_XS)
    ax.set_xlim(-0.7, len(c) - 0.3)
    ax.set_xlabel("chromosome", fontsize=FS_S)
    ax.set_ylabel("insertions")
    leg = ax.legend(frameon=False, fontsize=FS_XS, ncol=3, loc="lower left", bbox_to_anchor=(0.0, 1.06), borderaxespad=0,
                    handletextpad=0.3, columnspacing=0.8)
    ax.text(1.0, 1.06, "* BH < 0.05 vs genome, † vs TE bp", transform=ax.transAxes, fontsize=FS_XS, va="bottom",
            ha="right", color="#555555")
    _clean(ax)


def panel_b(fig):
    _perm_panel(fig, "accessory", "accessory chromosomes\nrandom over the genome", ("genome",))


def panel_c(fig):
    _perm_panel(fig, "accessory", "accessory chromosomes\nrandom over TE bp", ("TE",))


def panel_d(fig):
    _perm_panel(fig, "TE", "in TEs", ("genome",))


def panel_e(fig):
    _perm_panel(fig, "gene", "in genes", ("genome",))


def panel_f(fig):
    _perm_panel(fig, "intergenic", "intergenic", ("genome",))


def panel_g(fig):
    _perm_panel(fig, "H3K4me2", "in H3K4me2 peaks", ("genome", "TE"))


def panel_h(fig):
    _perm_panel(fig, "H3K9me3", "in H3K9me3 peaks", ("genome", "TE"))


def panel_i(fig):
    _perm_panel(fig, "H3K27me3", "in H3K27me3 peaks", ("genome", "TE"))


def panel_j(fig):
    if not _ok(fig, "classes"):
        return
    c = pd.read_csv(src("classes"), sep="\t").sort_values("perm_mean").reset_index(drop=True)
    ax = fig.add_axes([0.26, 0.16, 0.6, 0.66])
    y = np.arange(len(c))
    ax.barh(y, c.observed, 0.7, color=COL_OBS, lw=0, label="observed")
    ax.hlines(y, c.perm_q025, c.perm_q975, color=COL_TE, lw=0.8, zorder=3)
    ax.scatter(c.perm_mean, y, marker="D", s=A_DIAMOND_SIZE + 3, color=COL_TE, edgecolor="black", lw=0.3, zorder=4,
               label="expected: TE bp (2.5–97.5 %)")
    xmax = max(c.observed.max(), c.perm_q975.max())
    for i, r in c.iterrows():
        ax.text(xmax * 1.08, i, _p(r.P), va="center", ha="left", fontsize=FS_P, clip_on=False)
    ax.set_yticks(y, c["class"], fontsize=FS_XS)
    ax.set_xlim(0, xmax * 1.15)
    ax.set_xlabel("insertions", fontsize=FS_S)
    ax.set_title("TE class at the site", fontsize=FS_S, pad=12)
    ax.legend(frameon=False, fontsize=FS_XS, loc="lower left", bbox_to_anchor=(-0.3, 1.0), ncol=2,
              borderaxespad=0, handlelength=0.8, columnspacing=0.8)
    _clean(ax)


def panel_k(fig):
    if not _ok(fig, "fam"):
        return
    f = pd.read_csv(src("fam"), sep="\t")
    f = f[(f.insertions >= K_MIN_OBS) | (f.P_BH < 0.05)].sort_values("insertions", ascending=False).head(K_MAX)
    f = f.iloc[::-1].reset_index(drop=True)
    ax = fig.add_axes([0.42, 0.14, 0.54, 0.7])
    y = np.arange(len(f))
    h = 0.38
    ax.barh(y + h / 2, f.insertions, h, color=COL_OBS, lw=0, label="observed")
    ax.barh(y - h / 2, f.expected, h, color=COL_TE, lw=0, label="expected (TE bp share)")
    lab = [f"{str(r.family).replace('ZYMTRI_2023_FAMILY_', 'fam_')} ({r['class']})" for _, r in f.iterrows()]
    ax.set_yticks(y, lab, fontsize=FS_XS)
    for i, r in f.iterrows():
        if r.P_BH < 0.05:
            st = "***" if r.P_BH < 1e-3 else "**" if r.P_BH < 0.01 else "*"     # same rule as every PART3 figure
            ax.text(max(r.insertions, r.expected) + 0.3, i, st, va="center",
                    fontsize=FS_S)
    ax.set_xlabel("insertions", fontsize=FS_S)
    ax.set_title("TE families hit\n(binomial; BH: * < 0.05, ** < 0.01, *** < 0.001)", fontsize=FS_XS - 1, pad=12)
    ax.set_xlim(0, max(f.insertions.max(), f.expected.max()) * 1.15)
    ax.legend(frameon=False, fontsize=FS_XS, loc="lower right", bbox_to_anchor=(1.0, 1.03), ncol=2,
              borderaxespad=0, handlelength=0.8)
    _clean(ax)


def panel_l(fig):
    """jitter plot; random TE positions subsampled to L_SHOW_RANDOM points for display (test on all)."""
    if not _ok(fig, "kim"):
        return
    k = pd.read_csv(src("kim"), sep="\t")
    groups = ["insertion site", "random TE bp"]
    vals = [k.loc[k.source == g, "kimura"].dropna().to_numpy() for g in groups]
    ax = fig.add_axes([0.22, 0.2, 0.72, 0.62])
    rng = np.random.default_rng(9)
    for i, (v, col) in enumerate(zip(vals, (COL_OBS, COL_TE))):
        show = v if len(v) <= L_SHOW_RANDOM else rng.choice(v, L_SHOW_RANDOM, replace=False)
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(show)), show, s=3, color=col, lw=0,
                   alpha=0.7 if i == 0 else 0.35, zorder=2)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([i - 0.32, i + 0.32], [med, med], color="black", lw=1.2, zorder=3)
        ax.plot([i - 0.2, i + 0.2], [q1, q1], color="black", lw=0.5, zorder=3)
        ax.plot([i - 0.2, i + 0.2], [q3, q3], color="black", lw=0.5, zorder=3)
    P = stats.mannwhitneyu(vals[0], vals[1]).pvalue if all(len(v) for v in vals) else np.nan
    lab = [f"insertion site\n(n = {len(vals[0])})",
           f"random TE bp\n(n = {len(vals[1])}" + (f", {L_SHOW_RANDOM} shown)" if len(vals[1]) > L_SHOW_RANDOM
                                                  else ")")]
    ax.set_xticks([0, 1], lab, fontsize=FS_XS)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("Kimura distance of the TE")
    ax.set_title(f"age of the TE at the site\nWilcoxon {_p(P)} (median, IQR)", fontsize=FS_S, pad=3)
    ax.set_ylim(bottom=0)
    _clean(ax)


W3 = PAGE_W / 3
PANELS = {"a": (panel_a, (W_A, ROW_H["ac"])),
          "b": (panel_b, ((PAGE_W - W_A) / 2, ROW_H["ac"])), "c": (panel_c, ((PAGE_W - W_A) / 2, ROW_H["ac"])),
          **{k: (fn, (W3, ROW_H["df"])) for k, fn in zip("def", (panel_d, panel_e, panel_f))},
          **{k: (fn, (W3, ROW_H["gi"])) for k, fn in zip("ghi", (panel_g, panel_h, panel_i))},
          "j": (panel_j, (W3, ROW_H["jl"])), "k": (panel_k, (W3, ROW_H["jl"])), "l": (panel_l, (W3, ROW_H["jl"]))}
ROWS = [("ac", "abc"), ("df", "def"), ("gi", "ghi"), ("jl", "jkl")]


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
    if p in "bcdefghi":
        _perm_legend(fig)
    save(fig, f"{FIG}{p}")


def draw_page():
    fig = plt.figure(figsize=(PAGE_W * MM, sum(ROW_H.values()) * MM))
    rows = fig.subfigures(len(ROWS), 1, height_ratios=[ROW_H[r] for r, _ in ROWS], hspace=0.0)
    for sf_row, (_, labs) in zip(rows, ROWS):
        subs = sf_row.subfigures(1, len(labs), width_ratios=[PANELS[l][1][0] for l in labs], wspace=0.0) \
            if len(labs) > 1 else [sf_row]
        for sfig, lab in zip(np.atleast_1d(subs), labs):
            PANELS[lab][0](sfig)
            sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
        if labs == "ghi":
            _perm_legend(sf_row)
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
