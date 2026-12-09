#!/usr/bin/env python3
"""Supplementary Figure 7 — chromatin of IPO323 passenger TE copies.

  a  unique-read mappability per copy of new insertions, expressed no gain, expressed 5mC gain, not expressed
     and matched other TEs, in the four lines side by side. WT R3 SC2 uses its own assembly; the other lines use
     WT-parent coordinates and groups. Read counts come from the corresponding Euler mappability tables
  b  TE-body peak coverage of parents and evolved lines
  c  TE-body ANCOVA (or marked-copy panel if MARKED_ON_PAGE is enabled, followed by ANCOVA as d)
  Extra parent_body: parent TE-body chromatin (genome z; CHIP_10, each parent on its own assembly): per group and mark,
     WT and +dim2 medians and bootstrap 95 % CI for unique and all reads. Stars show paired Wilcoxon tests on
     shared copy IDs, BH-adjusted per read type across groups and marks; medians use all eligible copies per parent
  The previous panels (a mappability parents, b profiles, c body bars parents) are saved as old_a / old_b / old_c.
Steps:
  1. source data : FINAL/local/out/CHIP/* -> figures/source_data_renumbered/SuppFig7/SuppFig7_*.tsv
  2. plots       : panels -> figures/output_renumbered/SuppFig7<panel>.pdf/.png and the page -> SuppFig7.pdf/.png;
                   the main page contains both WT and +dim2
Usage:  python SuppFig7.py  |  python SuppFig7.py --panel parent_body  |  python SuppFig7.py --source-only
Upstream: CHIP_01_kmer_mappability.py, (Euler) CHIP_read_mappability.slurm, CHIP_02_parent_chromatin.py,
CHIP_10_body_tests.py.
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
"""
import os
import sys
import argparse
from itertools import combinations
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style
from figure_helpers import clean_axes as _clean

FIG = "SuppFig8"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "CHIP")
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
ROW_H = {"ab": 58, "c": 62}
W_A = 72
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
GROUPS = [("passenger", "passenger"), ("other TEs", "other TEs"), ("gene", "genes")]          # a
SUBGROUPS = [("passenger: not expressed", "passengers:\nnot expressed"),
             ("passenger: expressed, 5mC gain", "passengers:\nexpressed, 5mC gain"),
             ("passenger: expressed, no 5mC gain", "passengers:\nexpressed, no gain")]
C_GROUPS = SUBGROUPS + [("other TEs", "other TEs")]                                          # c
B_GROUPS = SUBGROUPS + [("other TEs", "other TEs (200-copy subset)")]                        # b
A_GROUPS = SUBGROUPS + GROUPS[1:]                                                              # a
GROUP_COL = {"passenger": style.RNA_GROUP_COLORS["passenger"], "other TEs": "#9a9a9a", "gene": style.sig(9),
             "passenger: not expressed": style.sig(3), "passenger: expressed, 5mC gain": style.sig(6),
             "passenger: expressed, no 5mC gain": style.sig(13)}
LINE_COL = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
LINE_LS = {"WT": "-", "+dim2": "--"}
P_FONT = 6
SHOW_DIM2 = True              # set per version in main(): with (SuppFig7) and without (SuppFig7_WTonly) +dim2


def LINES_SHOWN():
    return ("WT", "+dim2") if SHOW_DIM2 else ("WT",)
YLAB = "log2(ChIP / input)"
C_SHARED_Y = True            # c: one y axis for the three marks, symmetric around 0
C_STAT = "median"            # c: bar height = "median" (bootstrap 95 % CI; matches the rank tests) or "mean" (95 % CI)
LETTER_P = "P_stratified_BH" # c letters: "P_stratified_BH" (van Elteren, core / accessory strata) or
                             # "P_pairwise_MWU_BH" (unstratified Mann-Whitney)

FILES = {"feat": "SuppFig7old_features.tsv", "prof": "SuppFig7old_passenger_profiles.tsv",
         "groups": "SuppFig7old_groups.tsv", "pairwise": "SuppFig7old_pairwise.tsv",
         "map4": "SuppFig7a_mappability_per_copy.tsv", "map4g": "SuppFig7a_mappability_groups.tsv",
         "body4": "SuppFig7b_body_groups.tsv", "paired4": "SuppFig7b_body_paired.tsv",
         "body_vs": "SuppFig7_body_vs_matched.tsv", "body_pw": "SuppFig7_group_pairwise.tsv",
         "parent_body": "SuppFig7parent_body_groups.tsv", "parent_vs": "SuppFig7parent_body_vs_matched.tsv",
         "parent_pw": "SuppFig7parent_group_pairwise.tsv",
         "parent_paired": "SuppFig7parent_WT_vs_dim2_paired.tsv",
         "copy4": "SuppFig7b_body_per_copy.tsv", "pw4": "SuppFig7b_pairwise.tsv",
         "wd4": "SuppFig7b_WTvsdim2.tsv", "pk4": "SuppFig7b_body_peaks_groups.tsv",
         "pk4pw": "SuppFig7b_body_peaks_pairwise.tsv", "banc": "SuppFig7c_body_ancova.tsv",
         "bint": "SuppFig7c_body_interaction.tsv", "mk4": "SuppFig7_marked.tsv",
         "mk4pw": "SuppFig7_marked_pairwise.tsv", "pk4_all": "SuppFig7b_body_peaks_groups_allreads.tsv",
         "pk4pw_all": "SuppFig7b_body_peaks_pairwise_allreads.tsv",
         "pkpan": "SuppFig7b_panel_pairwise.tsv", "pkpan_all": "SuppFig7b_panel_pairwise_allreads.tsv",
         "pkch": "SuppFig7b_body_peak_change.tsv", "pkch_all": "SuppFig7b_body_peak_change_allreads.tsv",
         "mk_u": "SuppFig7_marked.tsv", "mk_a": "SuppFig7_marked_allreads.tsv",
         "mkpan_u": "SuppFig7_marked_panel_pairwise.tsv", "mkpan_a": "SuppFig7_marked_panel_pairwise_allreads.tsv"}
UPSTREAM = {"feat": "IPO323_parents_chip_per_feature.tsv", "prof": "IPO323_parents_passenger_profiles.tsv",
            "groups": "IPO323_parents_chip_groups.tsv", "pairwise": "IPO323_parents_chip_group_pairwise.tsv",
            "map4": "IPO323_lines_mappability_per_copy.tsv", "map4g": "IPO323_lines_mappability_groups.tsv",
            "body4": "IPO323_lines_body_groups.tsv", "paired4": "IPO323_lines_body_paired.tsv",
            "body_vs": "IPO323_lines_body_vs_matched.tsv", "body_pw": "IPO323_lines_group_pairwise.tsv",
            "parent_body": "IPO323_lines_body_groups.tsv", "parent_vs": "IPO323_lines_body_vs_matched.tsv",
            "parent_pw": "IPO323_lines_group_pairwise.tsv", "parent_paired": "IPO323_lines_parents_body_paired.tsv",
            "copy4": "IPO323_lines_body_per_copy.tsv", "pw4": "IPO323_lines_body_pairwise.tsv",
            "wd4": "IPO323_lines_body_WTvsdim2.tsv", "pk4": "IPO323_lines_body_peaks_groups.tsv",
            "pk4pw": "IPO323_lines_body_peaks_pairwise.tsv", "banc": "IPO323_lines_body_ancova.tsv",
            "bint": "IPO323_lines_body_interaction.tsv", "mk4": "IPO323_lines_body_marked.tsv",
            "mk4pw": "IPO323_lines_body_marked_pairwise.tsv", "pk4_all": "IPO323_lines_body_peaks_groups_allreads.tsv",
            "pk4pw_all": "IPO323_lines_body_peaks_pairwise_allreads.tsv",
            "pkch": "IPO323_lines_body_peak_change.tsv",
            "pkch_all": "IPO323_lines_body_peak_change_allreads.tsv",
            "pkpan": "IPO323_lines_body_peaks_panel_pairwise.tsv",
            "pkpan_all": "IPO323_lines_body_peaks_panel_pairwise_allreads.tsv",
            "mk_u": "IPO323_lines_body_marked.tsv", "mk_a": "IPO323_lines_body_marked_allreads.tsv",
            "mkpan_u": "IPO323_lines_body_marked_panel_pairwise.tsv",
            "mkpan_a": "IPO323_lines_body_marked_panel_pairwise_allreads.tsv"}
# new layout: four lines, groups as Fig 3c
LINES4 = [("IPO323_WT_parent", "IPO323 WT parent"), ("IPO323_WT_18C_R3_SC2", "IPO323 WT R3 SC2"),
          ("IPO323_dim2_parent", "IPO323 +dim2 parent"), ("IPO323_dim2_18C_R2_SC1", "IPO323 +dim2 R2 SC1")]
LINE4_COL = {l: (style.COL_MINUS if "_WT_" in l else style.COL_PLUS) for l, _ in LINES4}
GROUPS4 = [("new insertion", "new insertions"), ("passenger: expressed, no 5mC gain", "expressed, no gain"),
           ("passenger: expressed, 5mC gain", "expressed, 5mC gain"), ("passenger: not expressed", "not expressed"),
           ("other TEs", "other TEs (matched)")]
GROUP4_COL = {"new insertion": style.sig(14), "passenger: not expressed": style.sig(3),
              "passenger: expressed, 5mC gain": style.sig(6), "passenger: expressed, no 5mC gain": style.sig(13),
              "other TEs": "#555555"}
AX4_L, AX4_W = 0.14, 0.67     # a, b and c: shared x geometry (aligned); legends in the column on the right
B4_LAYOUT = "cols"           # b box: "rows" (one mark per row, full width) or "cols" (three marks side by side)
ROW_H4 = {"a": 50, "b": 70, "c": 150 if B4_LAYOUT == "rows" else 72, "d": 46}
B4_STYLE = "box"             # b: "box" (per-copy boxes + jitter; all reads = open diamond at the all-read median) or
                             # "bar" (median +- bootstrap CI bars, as Supp Fig 13b)
B4_TESTS = ("letters",)             # b: "letters" = groups within each line (CHIP_10, LETTER_P), "wt_dim2" = WT vs
                                    # +dim2 on the same copies (parent / evolved; CHIP_10), "evol" = parent vs evolved
B4_POINTS_MAX = 60           # b box: at most this many jittered copies per box (random subset, seed 3)
B4_CLIP = (0.01, 0.99)       # b box: shared y range = these quantiles of all values (points beyond drawn at the edge)


def src(k):
    return os.path.join(SRC, FILES[k])


def mappability_source(d):
    """Rebuild the four-line WT-coordinate comparison from the current WT/SC2 copy sets and read counts."""
    wt, sc2, dim2, dim2_sc = [line for line, _ in LINES4]
    parent = d[d.line == wt]
    evolved = d[d.line == sc2]
    if parent.empty or evolved.empty:
        raise ValueError("Panel a requires both WT-parent and WT-SC2 copy sets in the CHIP_10 mappability table")
    copies = pd.concat([parent, evolved, parent.assign(line=dim2), parent.assign(line=dim2_sc)], ignore_index=True)
    count_files = {
        wt: f"read_mappability_2wtParent_{wt}.tsv",
        dim2: f"read_mappability_2wtParent_{wt}.tsv",
        dim2_sc: f"read_mappability_2wtParent_{wt}_dim2SC1.tsv",
        sc2: f"read_mappability_2own_{sc2}.tsv",
    }
    counts = {}
    rows = []
    for line, filename in count_files.items():
        path = os.path.join(IN, filename)
        if path not in counts:
            counts[path] = pd.read_csv(path, sep="\t")
        r = counts[path]
        r = r[r["sample"].str.startswith(line + "_")]
        if r.empty:
            raise ValueError(f"No read-mappability counts for {line} in {path}")
        agg = r.groupby("feature")[["pairs_all", "pairs_unique"]].sum()
        x = copies[copies.line == line].drop(columns=["pct_unique", "pairs_all", "pairs_unique"],
                                             errors="ignore").join(agg, on="copy")
        x[["pairs_all", "pairs_unique"]] = x[["pairs_all", "pairs_unique"]].astype("Int64")
        x["pct_unique"] = (100 * x.pairs_unique / x.pairs_all.replace(0, np.nan)).where(x.pairs_all >= 10)
        rows.append(x)
    return pd.concat(rows, ignore_index=True)


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in UPSTREAM.items():
        p = os.path.join(IN, f)
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t", low_memory=False)
            if k == "feat":
                d = d[d.group.isin([g for g, _ in GROUPS])]
            elif k == "map4":
                d = mappability_source(d)
            elif k in ("parent_body", "parent_vs", "parent_pw"):
                d = d[d.line.isin([line for line, _ in LINES4 if line.endswith("parent")])]
            d.to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            if k in ("parent_body", "parent_vs", "parent_pw", "parent_paired", "banc", "bint"):
                raise FileNotFoundError(f"Missing {p}; run CHIP_10_body_tests.py")
            print(f"  WARNING: {p} not found (run CHIP_01 / CHIP_02 / CHIP_06 / CHIP_09)")
    print(f"Source data -> {SRC}")


def _ok(fig, k):
    if not os.path.exists(src(k)):
        fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")
        return False
    return True


def _p(p):
    if not np.isfinite(p):
        return "n.s."
    return "P < 1e-300" if p == 0 else (f"P = {p:.2g}" if p >= 1e-3 else f"P = {p:.0e}")


def _pnum(p):
    """Bare adjusted P, shared with Supp Fig 9 so the two peak panels match.
    State "BH-adjusted P" once in the figure legend instead of on every label."""
    if not np.isfinite(p):
        return "n.s."
    return "<1e-300" if p == 0 else (f"{p:.2g}" if p >= 1e-3 else f"{p:.0e}")


def _compact_letters(pairwise, mark, line, groups):
    qvals = {}
    rows = pairwise[(pairwise.mark == mark) & (pairwise.line == line)]
    col = LETTER_P if LETTER_P in rows.columns else "P_pairwise_MWU_BH"
    for r in rows.itertuples():
        qvals[frozenset((r.group_a, r.group_b))] = getattr(r, col)

    def compatible(subset):
        return all(qvals.get(frozenset(pair), np.nan) >= 0.05 for pair in combinations(subset, 2))

    cliques = []
    for size in range(1, len(groups) + 1):
        for subset in combinations(groups, size):
            if compatible(subset) and not any(
                    compatible(subset + (group,)) for group in groups if group not in subset):
                cliques.append(subset)
    labels = {group: "" for group in groups}
    cliques.sort(key=lambda c: min(groups.index(g) for g in c))   # letters in left-to-right order
    for i, clique in enumerate(cliques):
        letter = chr(ord("a") + i)
        for group in clique:
            labels[group] += letter
    return labels


def _jitter(ax, vals, cols, labels, ylabel, title):
    rng = np.random.default_rng(3)
    for i, (v, c) in enumerate(zip(vals, cols)):
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        show = v if len(v) <= 600 else rng.choice(v, 600, replace=False)
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(show)), show, s=1.5, color=c, lw=0, alpha=0.5, zorder=2)
        if len(v):
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            ax.plot([i - 0.33, i + 0.33], [med, med], color="black", lw=1.1, zorder=3)
            ax.plot([i, i], [q1, q3], color="black", lw=0.6, zorder=3)
            ax.text(i, 1.0, f"{med:.0f}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    fontsize=FS_XS - 0.5)
    ax.set_xticks(range(len(vals)), labels, fontsize=FS_XS - 0.5, rotation=45, ha="right")
    ax.set_xlim(-0.6, len(vals) - 0.4)
    ax.set_ylabel(ylabel, fontsize=FS_S)
    ax.set_title(title, fontsize=FS_S, pad=9)
    _clean(ax)


def panel_a(fig):
    if not _ok(fig, "feat"):
        return
    f = pd.read_csv(src("feat"), sep="\t")
    if "subgroup" not in f.columns:
        f["subgroup"] = None
    sel = lambda g: (f.subgroup == g) | ((f.group == g) & ~g.startswith("passenger"))   # noqa: E731
    cols = [GROUP_COL[g] for g, _ in A_GROUPS]
    labs = [l.replace("passengers:\n", "") for _, l in A_GROUPS]
    ax1 = fig.add_axes([0.13, 0.3, 0.36, 0.52])
    _jitter(ax1, [f.loc[sel(g), "pct_unique_kmer"] for g, _ in A_GROUPS], cols, labs,
            "uniquely mappable (%)", "k-mer (150 bp)")
    ax1.set_ylim(0, 105)
    ax2 = fig.add_axes([0.62, 0.3, 0.36, 0.52])
    if "read_pct_unique_WT" in f.columns:
        _jitter(ax2, [f.loc[sel(g), "read_pct_unique_WT"] for g, _ in A_GROUPS], cols, labs,
                "uniquely mapped reads (%)", "reads (WT parent)")
        ax2.set_ylim(0, 105)
    else:                                                       # proxy until the Euler job has run
        ref = f.loc[f.group == "gene", "input_cov_WT"].median()
        _jitter(ax2, [100 * f.loc[sel(g), "input_cov_WT"] / ref for g, _ in A_GROUPS], cols, labs,
                "unique input coverage (% of genes)", "reads: input (WT parent)")
    fig.text(0.13, 0.015, "first three = passengers", fontsize=FS_XS, color="#555555")


def panel_b(fig):
    if not _ok(fig, "prof"):
        return
    d = pd.read_csv(src("prof"), sep="\t")
    w = 0.26
    # x layout: upstream -> [0, 1), body -> [1, 2), downstream -> [2, 3)
    d["xp"] = np.where(d.region == "up", (d.x + 2000) / 2000, np.where(d.region == "body", 1 + d.x, 2 + d.x / 2000))
    axes = []
    available = set(d["set"].dropna()) if "set" in d.columns else set()
    passenger_groups = [item for item in SUBGROUPS if item[0] in available]
    if not passenger_groups and "passenger" in available:
        passenger_groups = [("passenger", "passenger")]
    groups_to_plot = passenger_groups + [item for item in B_GROUPS if item[0] == "other TEs"
                                         and item[0] in available]
    if "set" not in d.columns:
        groups_to_plot = [("passenger", "passenger")]
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.1 + k * 0.31, 0.34, w, 0.5])
        for st, _ in groups_to_plot:
            for g in LINES_SHOWN():
                x = d[(d.mark == m) & (d.line == g) & (d.read_type == "all")]
                x = (x[x["set"] == st] if "set" in x.columns else x).sort_values("xp")
                col = GROUP_COL[st]
                ax.fill_between(x.xp, x["mean"] - x.se, x["mean"] + x.se, color=col, alpha=0.07, lw=0)
                ax.plot(x.xp, x["mean"], color=col, ls=LINE_LS[g], lw=0.8, alpha=0.35)
                x = d[(d.mark == m) & (d.line == g) & (d.read_type == "unique")]
                x = (x[x["set"] == st] if "set" in x.columns else x).sort_values("xp")
                ax.fill_between(x.xp, x["mean"] - x.se, x["mean"] + x.se, color=col, alpha=0.15, lw=0)
                ax.plot(x.xp, x["mean"], color=col, ls=LINE_LS[g], lw=1.0)
        ax.axvline(1, color="grey", lw=0.4, ls=":")
        ax.axvline(2, color="grey", lw=0.4, ls=":")
        ax.axhline(0, color="grey", lw=0.4)
        ax.set_xticks([0, 1, 2, 3], ["-2 kb", "start", "end", "+2 kb"], fontsize=FS_XS)
        ax.set_xlim(0, 3)
        ax.set_title(m, fontsize=FS_S, pad=3)
        if k == 0:
            ax.set_ylabel(YLAB)
        _clean(ax)
        axes.append(ax)
    nn = {}
    if "set" in d.columns:
        for st, _ in groups_to_plot:
            q = d[(d["set"] == st) & (d.region == "body") & (d.line == "WT") &
                  (d.read_type == "unique")]
            nn[st] = int(q.n.max()) if len(q) else 0
    h = [Line2D([], [], color=GROUP_COL[st], lw=1.2, label=f"{lab.replace(chr(10), ' ')} (n = {nn.get(st, 0)})")
         for st, lab in groups_to_plot] + \
        ([Line2D([], [], color="black", ls="-", lw=1, label="WT parent"),
          Line2D([], [], color="black", ls="--", lw=1, label="+dim2 parent (mapped on WT)")] if SHOW_DIM2 else []) + \
        [Line2D([], [], color="black", lw=1, alpha=1, label="unique reads"),
         Line2D([], [], color="black", lw=1, alpha=0.35, label="all reads")]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0),
               columnspacing=1.0, handlelength=1.6)
    fig.text(0.99, 0.97, "mean ± SE; translucent curves = all reads", ha="right", va="top", fontsize=FS_XS,
             color="#555555")


def panel_c(fig):
    if not _ok(fig, "groups"):
        return
    if not _ok(fig, "pairwise"):
        return
    s = pd.read_csv(src("groups"), sep="\t")
    pairwise = pd.read_csv(src("pairwise"), sep="\t")
    w = 0.38 if SHOW_DIM2 else 0.65
    comparison_groups = [g for g, _ in C_GROUPS]
    axes_c, lims_c = [], []
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.3, 0.26, 0.45])
        letters = {line: _compact_letters(pairwise, m, line, comparison_groups) for line in LINES_SHOWN()}
        ci_tops = {}
        plotted_cis = []
        for i, (g, lab) in enumerate(C_GROUPS):
            for j, ln in enumerate(LINES_SHOWN()):
                r = s[(s.group == g) & (s.mark == m) & (s.line == ln)]
                if not len(r):
                    continue
                r = r.iloc[0]
                if C_STAT == "median" and "median_ci95_low" in r.index:
                    mv, lo, hi = r["median"], r.median_ci95_low, r.median_ci95_high
                    amv, alo, ahi = r.all_median, r.all_median_ci95_low, r.all_median_ci95_high
                else:
                    mv, lo, hi = r["mean"], r.ci95_low, r.ci95_high
                    amv, alo, ahi = r.all_mean, r.all_ci95_low, r.all_ci95_high
                xs = i + (j - 0.5) * w if SHOW_DIM2 else i
                bar_w = w * 0.95
                ax.bar(xs, mv, w * 0.95, color=GROUP_COL[g], alpha=1.0 if ln == "WT" else 0.45,
                       edgecolor=LINE_COL[ln], lw=0.8, hatch=None if ln == "WT" else "////")
                ax.errorbar(xs, mv, yerr=[[mv - lo], [hi - mv]], fmt="none",
                            ecolor="black", elinewidth=0.5)
                ax.bar(xs, amv, bar_w * 0.68, color=GROUP_COL[g], alpha=0.22, edgecolor="#333333",
                       linestyle="--", linewidth=0.8, zorder=4)
                ax.errorbar(xs, amv,
                            yerr=[[amv - alo], [ahi - amv]],
                            fmt="none", ecolor="#333333", elinewidth=0.45, capsize=1, alpha=0.65, zorder=5)
                ci_tops[(g, ln)] = hi
                plotted_cis.extend([lo, hi, alo, ahi])
            r = s[(s.group == g) & (s.mark == m)]
            if len(r) and SHOW_DIM2:
                ax.text(i, 1.01, _p(r.P_paired_wilcoxon.iloc[0]).replace("P = ", "").replace("P ", ""), ha="center", va="bottom",
                        fontsize=P_FONT - 1.5, rotation=45, transform=ax.get_xaxis_transform())
        y_span = max(plotted_cis) - min(plotted_cis) if plotted_cis else 1
        for i, (g, _) in enumerate(C_GROUPS):
            for j, ln in enumerate(LINES_SHOWN()):
                xs = i + (j - 0.5) * w if SHOW_DIM2 else i
                if (g, ln) in ci_tops:
                    ax.text(xs, 0.91, letters[ln][g], transform=ax.get_xaxis_transform(),
                            ha="center", va="bottom", fontsize=P_FONT - 1, color="#333333")
        if plotted_cis and not C_SHARED_Y:
            ax.set_ylim(min(plotted_cis) - y_span * 0.08, max(plotted_cis) + y_span * 0.33)
        lims_c += [v for v in plotted_cis if np.isfinite(v)]
        axes_c.append(ax)
        ax.axhline(0, color="black", lw=0.5)
        ax.set_xticks(range(len(C_GROUPS)), [l.replace("passengers:\n", "") if "\n" in l else l for _, l in C_GROUPS],
                      fontsize=FS_XS - 0.5, rotation=40, ha="right")
        ax.set_title(m, fontsize=FS_S, pad=14)
        if k == 0:
            ax.set_ylabel(YLAB + f", body ({C_STAT})")
        elif C_SHARED_Y:
            ax.tick_params(labelleft=False)
        _clean(ax)
    if C_SHARED_Y and lims_c:                                  # shared, symmetric y axis (room for the letters)
        L = max(abs(v) for v in lims_c) * 1.35
        for ax in axes_c:
            ax.set_ylim(-L, L)
    if SHOW_DIM2:
        h = [Patch(facecolor="#bbbbbb", edgecolor=LINE_COL["WT"], label="WT parent"),
             Patch(facecolor="#e6e6e6", edgecolor=LINE_COL["+dim2"], hatch="////", label="+dim2 parent"),
             Patch(facecolor="#bbbbbb", edgecolor="#333333", linestyle="--", alpha=0.22, label="all-read overlay")]
        fig.legend(handles=h, loc="upper right", ncol=3, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 1.0))
        fig.text(0.07, 0.97, ("median ± bootstrap 95 % CI" if C_STAT == "median" else "mean ± 95 % CI") +
                 "; rotated P and letters use unique reads; letters: " +
                 ("van Elteren (core / accessory strata)" if LETTER_P == "P_stratified_BH" else "Mann–Whitney U") +
                 ", BH; translucent dashed-outline bars = all reads", fontsize=FS_XS, va="top", color="#555555")
    else:
        h = [Patch(facecolor="#bbbbbb", edgecolor=LINE_COL["WT"], label="unique reads"),
             Patch(facecolor="#bbbbbb", edgecolor="#333333", linestyle="--", alpha=0.22, label="all-read overlay")]
        fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 1.0))
        fig.text(0.07, 0.97, "IPO323 WT parent; " + ("median ± bootstrap 95 % CI" if C_STAT == "median" else
                             "mean ± 95 % CI") + "; letters: unique reads, " +
                 ("van Elteren test stratified by core / accessory chromosome" if LETTER_P == "P_stratified_BH"
                  else "Mann–Whitney U") + ", BH (shared letters = n.s.)", fontsize=FS_XS, va="top",
                 color="#555555")


def panel_map4(fig):
    """unique-read mappability per copy (% of the read pairs on the copy uniquely mapped, MAPQ >= 30; ChIP + input
    of the line pooled; CHIP_09) per group, the four lines side by side (WT parent, +dim2 parent, +dim2 SC1 on the WT
    parent assembly; WT SC2 on its own assembly; new insertions only there): boxes (IQR, median) + points."""
    if not _ok(fig, "map4"):
        return
    d = pd.read_csv(src("map4"), sep="\t")
    ax = fig.add_axes([AX4_L, 0.24, AX4_W, 0.64])
    bw = 0.19
    rng = np.random.default_rng(3)
    for i in range(1, len(GROUPS4)):
        ax.axvline(i - 0.5, color="#e0e0e0", lw=0.5, zorder=0)
    for i, (g, _) in enumerate(GROUPS4):
        for j, (ln, _) in enumerate(LINES4):
            q = d[(d.group == g) & (d.line == ln)].dropna(subset=["pct_unique"])
            v = q.pct_unique.to_numpy()
            if not len(v):
                continue
            x = i + (j - 1.5) * bw
            par = ln.endswith("parent")
            pts = v if len(v) <= 60 else rng.choice(v, 60, replace=False)
            ax.scatter(x + rng.uniform(-bw * 0.4, bw * 0.4, len(pts)), pts, s=1.5, color="#9a9a9a", lw=0,
                       alpha=0.45, zorder=1)
            b = ax.boxplot(v, positions=[x], widths=bw * 0.7, showfliers=False, patch_artist=True,
                           medianprops=dict(color="black", lw=0.9), whiskerprops=dict(lw=0.6, color=LINE4_COL[ln]),
                           capprops=dict(lw=0.6, color=LINE4_COL[ln]), boxprops=dict(lw=0.7), zorder=2)
            b["boxes"][0].set_facecolor(LINE4_COL[ln] if par else "white")
            b["boxes"][0].set_edgecolor(LINE4_COL[ln])
            if not par:
                b["boxes"][0].set_hatch("////")
            if q.pairs_all.sum() > 0:                         # pooled: all unique pairs / all pairs of the group
                ax.scatter(x, 100 * q.pairs_unique.sum() / q.pairs_all.sum(), marker="D", s=9, facecolor="white",
                           edgecolor="black", lw=0.6, zorder=4)
            ax.text(x, -9, f"{len(v)}", ha="center", va="top", fontsize=FS_XS - 2, color="#777777")
    ax.set_ylim(-14, 104)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xticks(range(len(GROUPS4)), [l for _, l in GROUPS4], fontsize=FS_XS)
    for (g, _), t in zip(GROUPS4, ax.get_xticklabels()):
        t.set_color(GROUP4_COL[g])
    ax.set_xlim(-0.6, len(GROUPS4) - 0.4)
    ax.set_ylabel("uniquely mapped read pairs\n(% of pairs on the copy)", fontsize=FS_XS)
    ax.tick_params(labelsize=FS_XS)
    _clean(ax)
    h = [Patch(facecolor=LINE4_COL[l] if l.endswith("parent") else "white", edgecolor=LINE4_COL[l],
               hatch=None if l.endswith("parent") else "////", lw=0.6, label=lab) for l, lab in LINES4] + \
        [Line2D([], [], ls="", marker="D", markersize=3, markerfacecolor="white", markeredgecolor="black",
                markeredgewidth=0.6, label="pooled % (all unique /\nall pairs of the group)")]
    fig.legend(handles=h, loc="center left", ncol=1, frameon=False, fontsize=FS_XS,
               bbox_to_anchor=(AX4_L + AX4_W + 0.015, 0.58))


def panel_body4_box(fig):
    """body chromatin per copy (genome z; CHIP_06) by group, the four lines side by side: boxes (IQR, median,
    whiskers 1.5 IQR) with jittered copies (unique reads); open diamond = all-read median (incl. multimapping);
    stars = parent vs evolved on the same copies (paired Wilcoxon, BH; CHIP_06)."""
    if not _ok(fig, "copy4"):
        return
    d = pd.read_csv(src("copy4"), sep="\t")
    pw = pd.read_csv(src("paired4"), sep="\t") if os.path.exists(src("paired4")) else pd.DataFrame()
    pg = pd.read_csv(src("pw4"), sep="\t") if os.path.exists(src("pw4")) else pd.DataFrame()
    wd = pd.read_csv(src("wd4"), sep="\t") if os.path.exists(src("wd4")) else pd.DataFrame()
    pairs = {"WT": ("IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"), "+dim2": ("IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")}
    rng = np.random.default_rng(3)
    bw = 0.19
    allv = np.concatenate([d[m].dropna().to_numpy() for m in MARKS])
    lo, hi = np.quantile(allv, B4_CLIP)
    L = max(abs(lo), abs(hi)) * 1.08
    rows_ = B4_LAYOUT == "rows"
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([AX4_L, 0.69 - k * 0.27, AX4_W, 0.22] if rows_ else [0.07 + k * 0.32, 0.3, 0.27, 0.54])
        for i, (g, _) in enumerate(GROUPS4):
            for j, (ln, _) in enumerate(LINES4):
                q = d[(d.group == g) & (d.line == ln)]
                v = q[m].dropna().to_numpy()
                if not len(v):
                    continue
                x = i + (j - 1.5) * bw
                par = ln.endswith("parent")
                pts = v if len(v) <= B4_POINTS_MAX else rng.choice(v, B4_POINTS_MAX, replace=False)
                ax.scatter(x + rng.uniform(-bw * 0.4, bw * 0.4, len(pts)), np.clip(pts, -L, L),
                           s=1.5 if rows_ else 1.2, color="#9a9a9a", lw=0, alpha=0.45, zorder=1)
                b = ax.boxplot(v, positions=[x], widths=bw * 0.7, showfliers=False, patch_artist=True,
                               medianprops=dict(color="black", lw=0.9), whiskerprops=dict(lw=0.6, color=LINE4_COL[ln]),
                               capprops=dict(lw=0.6, color=LINE4_COL[ln]), boxprops=dict(lw=0.7), zorder=2)
                b["boxes"][0].set_facecolor(LINE4_COL[ln] if par else "white")
                b["boxes"][0].set_edgecolor(LINE4_COL[ln])
                if not par:
                    b["boxes"][0].set_hatch("////")
                va = q[f"{m}_all"].dropna().to_numpy() if f"{m}_all" in q.columns else np.array([])
                if len(va):                                   # all reads: transparent dashed-outline overlay
                    ba = ax.boxplot(va, positions=[x], widths=bw * 0.88, showfliers=False, showcaps=False,
                                    patch_artist=True, zorder=3)
                    ba["boxes"][0].set_facecolor((*matplotlib.colors.to_rgb(LINE4_COL[ln]), 0.15))
                    ba["boxes"][0].set_edgecolor("#555555")
                    ba["boxes"][0].set_linewidth(0.5)
                    ba["boxes"][0].set_linestyle("--")
                    for ln_ in ba["whiskers"] + ba["medians"]:
                        ln_.set_color("#555555")
                        ln_.set_linewidth(0.5)
                        ln_.set_linestyle("--")
            if "evol" in B4_TESTS:
                for gt, (par_l, ev_l) in pairs.items():
                    r = pw[(pw.genotype == gt) & (pw.group == g) & (pw.mark == m)] if len(pw) else pw
                    if len(r):
                        jj = [l for l, _ in LINES4].index(par_l)
                        ax.text(i + (jj - 1.0) * bw, 1.0, _stars4(r.P_BH.iloc[0]),
                                transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS - 1,
                                color=LINE4_COL[par_l])
            if "wt_dim2" in B4_TESTS and len(wd):
                lab = []
                for stage, tag in (("parent", "P"), ("evolved", "E")):
                    r = wd[(wd.stage == stage) & (wd.group == g) & (wd.mark == m)]
                    if len(r):
                        lab.append(f"{tag} {_stars4(r.P_paired_wilcoxon_BH.iloc[0])}")
                if lab:
                    ax.text(i, 1.13, "WT vs +dim2: " + " · ".join(lab), transform=ax.get_xaxis_transform(),
                            ha="center", va="bottom", fontsize=FS_XS - 1.5, color="black")
        if "letters" in B4_TESTS and len(pg):
            for j, (ln, _) in enumerate(LINES4):
                gs = [g for g, _ in GROUPS4 if len(d[(d.group == g) & (d.line == ln)][m].dropna())]
                lt = _compact_letters(pg, m, ln, gs) if len(gs) > 1 else {}
                for i, (g, _) in enumerate(GROUPS4):
                    if g in lt:
                        ax.text(i + (j - 1.5) * bw, 1.01, lt[g], transform=ax.get_xaxis_transform(), ha="center",
                                va="bottom", fontsize=FS_XS - 1.5, color=LINE4_COL[ln])
        ax.axhline(0, color="black", lw=0.5)
        ax.set_ylim(-L, L)
        ax.set_xticks(range(len(GROUPS4)), [l for _, l in GROUPS4] if (not rows_ or k == len(MARKS) - 1) else [],
                      rotation=0 if rows_ else 35, ha="center" if rows_ else "right", fontsize=FS_XS)
        for (g, _), t in zip(GROUPS4, ax.get_xticklabels()):
            t.set_color(GROUP4_COL[g])
        ax.set_xlim(-0.6, len(GROUPS4) - 0.4)
        ax.tick_params(labelsize=FS_XS)
        if rows_:
            ax.set_ylabel(f"{m}\nbody log2(ChIP / input)\n(genome z)", fontsize=FS_XS)
            for i in range(1, len(GROUPS4)):
                ax.axvline(i - 0.5, color="#e0e0e0", lw=0.5, zorder=0)
        else:
            ax.set_title(m, fontsize=FS_S, pad=9)
            if k == 0:
                ax.set_ylabel("body log2(ChIP / input)\n(genome z, per copy)", fontsize=FS_XS)
            else:
                ax.tick_params(labelleft=False)
        _clean(ax)
    h = [Patch(facecolor=LINE4_COL[l] if l.endswith("parent") else "white", edgecolor=LINE4_COL[l],
               hatch=None if l.endswith("parent") else "////", lw=0.6, label=lab) for l, lab in LINES4] + \
        [Patch(facecolor=(0.5, 0.5, 0.5, 0.15), edgecolor="#555555", linestyle="--", lw=0.5,
               label="all reads\n(incl. multimapping)")]
    if rows_:
        fig.legend(handles=h, loc="center left", ncol=1, frameon=False, fontsize=FS_XS,
                   bbox_to_anchor=(AX4_L + AX4_W + 0.015, 0.55), labelspacing=0.8)
    else:
        fig.legend(handles=h, loc="lower center", ncol=5, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0),
                   columnspacing=1.0)
    fig.text(AX4_L if rows_ else 0.07, 0.985, "per copy, unique reads (opaque): box = IQR and median, whiskers 1.5 × IQR; all reads = transparent dashed overlay; points = copies "
             f"(≤ {B4_POINTS_MAX} per box); y shared, {int(100 * B4_CLIP[0])}–{int(100 * B4_CLIP[1])} % range. Letters "
             "(colour = line): groups within each line, unique reads, " + ("van Elteren (core / accessory)" if
             LETTER_P == "P_stratified_BH" else "Mann–Whitney") + ", BH (shared letter = n.s.); WT vs +dim2 on the "
             "same copies: P = parents, E = evolved lines (paired Wilcoxon, BH)", fontsize=FS_XS - 0.5, va="top", color="#555555")


def _stars4(p):
    return "" if not np.isfinite(p) else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."


def body_level_bars(fig, lines, keys):
    """Median body genome-z per group, with separate read-type confidence intervals and within-line tests."""
    for key in keys:
        if not os.path.exists(src(key)):
            raise FileNotFoundError(f"Body-level source data not found: {src(key)}")
    summary, vs, pairwise = (pd.read_csv(src(key), sep="\t") for key in keys)
    shown = summary[summary.line.isin([line for line, _ in lines])]
    lim = np.nanmax(np.abs(shown[["median_ci95_low", "median_ci95_high"]].to_numpy(float))) * 1.15
    if not np.isfinite(lim) or lim == 0:
        raise ValueError("Body-level summaries have no finite confidence intervals")
    width = 0.34
    row_h = 0.80 / len(lines)
    for row, (line, line_label) in enumerate(lines):
        y = 0.12 + (len(lines) - row - 1) * row_h + 0.18 * row_h
        for k, mark in enumerate(MARKS):
            ax = fig.add_axes([0.08 + k * 0.305, y, 0.265, 0.57 * row_h])
            groups = [(g, label) for g, label in GROUPS4
                      if g != "new insertion" or line == "IPO323_WT_18C_R3_SC2"]
            group_ids = [g for g, _ in groups]
            for j, rd in enumerate(("unique", "all")):
                v = vs[(vs.line == line) & (vs.mark == mark) & (vs.read_type == rd)]
                p = pairwise[(pairwise.line == line) & (pairwise.mark == mark) & (pairwise.read_type == rd)]
                q = {frozenset((r.group, "other TEs")): r.P_MWU_BH for r in v.itertuples()}
                q.update({frozenset((r.group_a, r.group_b)): r.P_stratified_BH for r in p.itertuples()})
                comparisons = [q.get(frozenset(pair), np.nan) for pair in combinations(group_ids, 2)]
                if not all(np.isfinite(value) for value in comparisons):
                    raise ValueError(f"Missing adjusted group comparison for {line}, {mark}, {rd}")
                letters = _cld(group_ids, q)
                for i, (g, _) in enumerate(groups):
                    r = shown[(shown.line == line) & (shown.mark == mark) & (shown.group == g) &
                              (shown.read_type == rd)]
                    if len(r) != 1:
                        raise ValueError(f"Expected one body summary for {line}, {mark}, {g}, {rd}; got {len(r)}")
                    r = r.iloc[0]
                    x = i + (j - 0.5) * width
                    ax.bar(x, r["median"], width * 0.9, color=GROUP4_COL[g], alpha=1 if rd == "unique" else 0.3,
                           edgecolor="black" if rd == "all" else GROUP4_COL[g], linewidth=0.5,
                           linestyle="--" if rd == "all" else "-")
                    ax.errorbar(x, r["median"],
                                yerr=[[r["median"] - r.median_ci95_low], [r.median_ci95_high - r["median"]]],
                                fmt="none", ecolor="black", elinewidth=0.5, capsize=1)
                    ax.text(x, 1.01, letters[g], transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                            color="black" if rd == "unique" else "#888888", fontsize=FS_XS)
            ax.axhline(0, color="black", lw=0.5)
            ax.set_ylim(-lim, lim)
            ax.set_xticks(range(len(groups)), [label for _, label in groups], rotation=30, ha="right", fontsize=FS_XS)
            ax.set_xlim(-0.6, len(groups) - 0.4)
            ax.tick_params(labelsize=FS_XS)
            ax.set_title(f"{line_label}: {mark}", fontsize=FS_S, pad=9)
            if k == 0:
                ax.set_ylabel("body genome z\n(median)", fontsize=FS_XS)
            else:
                ax.tick_params(labelleft=False)
            _clean(ax)
    fig.legend(handles=[Patch(facecolor="#777777", label="unique reads"),
                        Patch(facecolor="#777777", alpha=0.3, edgecolor="black", linestyle="--",
                              label="all reads")], loc="lower center", ncol=2, frameon=False, fontsize=FS_XS,
               bbox_to_anchor=(0.5, 0.0))
    fig.text(0.08, 0.99, "Median ± bootstrap 95% CI; letters: unique (black), all reads (grey); "
             "Mann–Whitney vs matched TEs, van Elteren between passenger groups\n"
             "Separate BH families per read type across all four lines; shared letters = not significant",
             fontsize=FS_XS, va="top")


def panel_parent_body(fig):
    """Compare parent medians and paired-copy tests using each parent's own assembly."""
    for key in ("parent_body", "parent_paired"):
        if not os.path.exists(src(key)):
            raise FileNotFoundError(f"Body-level source data not found: {src(key)}")
    summary = pd.read_csv(src("parent_body"), sep="\t")
    paired = pd.read_csv(src("parent_paired"), sep="\t")
    lines = [line for line in LINES4 if line[0].endswith("parent")]
    groups = [(g, label) for g, label in GROUPS4 if g != "new insertion"]
    lim = np.nanmax(np.abs(summary[["median_ci95_low", "median_ci95_high"]].to_numpy(float))) * 1.15
    if not np.isfinite(lim) or lim == 0:
        raise ValueError("Parent body summaries have no finite confidence intervals")
    width = 0.34
    for row, rd in enumerate(("unique", "all")):
        for k, mark in enumerate(MARKS):
            ax = fig.add_axes([0.08 + k * 0.305, 0.59 - row * 0.40, 0.265, 0.24])
            for i, (g, _) in enumerate(groups):
                for j, (line, _) in enumerate(lines):
                    r = summary[(summary.line == line) & (summary.mark == mark) & (summary.group == g) &
                                (summary.read_type == rd)]
                    if len(r) != 1:
                        raise ValueError(f"Expected one parent body summary for {line}, {mark}, {g}, {rd}; got {len(r)}")
                    r = r.iloc[0]
                    x = i + (j - 0.5) * width
                    ax.bar(x, r["median"], width * 0.9, color=LINE4_COL[line])
                    ax.errorbar(x, r["median"],
                                yerr=[[r["median"] - r.median_ci95_low], [r.median_ci95_high - r["median"]]],
                                fmt="none", ecolor="black", elinewidth=0.5, capsize=1)
                test = paired[(paired.group == g) & (paired.mark == mark) & (paired.read_type == rd)]
                if len(test) != 1 or not np.isfinite(test.P_paired_wilcoxon_BH.iloc[0]):
                    raise ValueError(f"Missing adjusted WT vs +dim2 test for {mark}, {g}, {rd}")
                ax.text(i, 1.01, _stars4(test.P_paired_wilcoxon_BH.iloc[0]),
                        transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS)
            ax.axhline(0, color="black", lw=0.5)
            ax.set_ylim(-lim, lim)
            ax.set_xticks(range(len(groups)), [label for _, label in groups], rotation=30, ha="right", fontsize=FS_XS)
            ax.set_xlim(-0.6, len(groups) - 0.4)
            ax.tick_params(labelsize=FS_XS)
            ax.set_title(f"{mark} ({rd} reads)", fontsize=FS_S, pad=9)
            if k == 0:
                ax.set_ylabel("body genome z\n(median)", fontsize=FS_XS)
            else:
                ax.tick_params(labelleft=False)
            _clean(ax)
    fig.legend(handles=[Patch(facecolor=LINE4_COL[line], label=label) for line, label in lines],
               loc="lower center", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0))
    fig.text(0.08, 0.99, "Median ± bootstrap 95% CI, all eligible copies; WT vs +dim2: paired Wilcoxon on shared "
             "copies, BH per read type across groups and marks.\n"
             "Stars: * adjusted P < 0.05, ** < 0.01, *** < 0.001; n.s. = not significant. Each parent on its own assembly.",
             fontsize=FS_XS, va="top")


def panel_body4_bar(fig):
    body_level_bars(fig, LINES4, ("body4", "body_vs", "body_pw"))


def panel_body4(fig):
    (panel_body4_box if B4_STYLE == "box" else panel_body4_bar)(fig)


PK_READS = "all"             # b: peak sets from "all" reads (incl. multimappers; 6_peaksets_all) or "unique" reads
PK_TEST = None               # b: letters off - the panel reports the two tests of Supp Fig 8b instead
#                            (former b letters: "perm" (permutation test of the difference in mean coverage, within core /
                             # accessory; matches the bars), "rank" (van Elteren / MWU, LETTER_P) or None (no letters)
PK_METRIC = "auto"           # b: "auto" = mappable bp for unique-read peaks, all bp for all-read peaks (multimappers
                             # cover nearly every bp, so a mappability denominator does not apply); or force
                             # "mappable_bp" / "all_bp"
   # b: "mappable_bp" (% of the mappable body bp in peaks) or "all_bp" (% of all body bp)


def panel_bodypeaks(fig):
    """is the copy marked in that line? % of the TE body bp in consensus peaks (>= 2/3 replicates; CHIP_12), mean +- SE
    per group, the four lines side by side (parent filled, evolved hatched); letters = groups within each line (van
    Elteren core / accessory or MWU, LETTER_P; BH)."""
    if not _ok(fig, "pk4"):
        return
    kg, kp = ("pk4_all", "pk4pw_all") if PK_READS == "all" else ("pk4", "pk4pw")
    if not _ok(fig, kg):
        return
    G = pd.read_csv(src(kg), sep="\t")
    pg = pd.read_csv(src(kp), sep="\t") if os.path.exists(src(kp)) else pd.DataFrame()
    if "metric" in G.columns:
        G = G[G.metric == _pk_metric()]
    if len(pg) and "metric" in pg.columns:
        pg = pg[pg.metric == _pk_metric()].copy()
    if PK_TEST is None:
        pg = pd.DataFrame()
    elif PK_TEST == "perm" and len(pg) and "P_perm_mean_BH" in pg.columns:
        pg["P_stratified_BH"] = pg["P_pairwise_MWU_BH"] = pg["P_perm_mean_BH"]
    bw = 0.19
    axes, top = [], 0
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.3, 0.27, 0.52])
        for j, (ln, _) in enumerate(LINES4):
            par = ln.endswith("parent")
            gs = [g for g, _ in GROUPS4 if len(G[(G.line == ln) & (G.group == g) & (G.mark == m)])]
            lt = _compact_letters(pg, m, ln, gs) if (len(pg) and len(gs) > 1) else {}
            for i, (g, _) in enumerate(GROUPS4):
                r = G[(G.line == ln) & (G.group == g) & (G.mark == m)]
                if not len(r):
                    continue
                r = r.iloc[0]
                x = i + (j - 1.5) * bw
                ax.bar(x, r["mean"], bw * 0.9, facecolor=LINE4_COL[ln] if par else "white", edgecolor=LINE4_COL[ln],
                       hatch=None if par else "////", lw=0.6)
                if np.isfinite(r.se):
                    ax.errorbar(x, r["mean"], yerr=r.se, fmt="none", ecolor="black", elinewidth=0.45)
                top = max(top, r["mean"] + (r.se if np.isfinite(r.se) else 0))
                if g in lt:
                    ax.text(x, 1.0, lt[g], transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                            fontsize=FS_XS + 0.5, color=LINE4_COL[ln], fontweight="bold")
        for i in range(1, len(GROUPS4)):
            ax.axvline(i - 0.5, color="#e0e0e0", lw=0.5, zorder=0)
        ax.set_xticks(range(len(GROUPS4)), [l for _, l in GROUPS4], rotation=35, ha="right", fontsize=FS_XS)
        for (g, _), t in zip(GROUPS4, ax.get_xticklabels()):
            t.set_color(GROUP4_COL[g])
        ax.set_xlim(-0.6, len(GROUPS4) - 0.4)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=8)
        if k == 0:
            ax.set_ylabel(("% of the mappable TE body" if _pk_metric() == "mappable_bp" else "% of the TE body") +
                          "\nin consensus peaks", fontsize=FS_XS)
        _clean(ax)
        axes.append(ax)
    for ax in axes:
        ax.set_ylim(0, max(top * 1.1, 1))
    h = [Patch(facecolor=LINE4_COL[l] if l.endswith("parent") else "white", edgecolor=LINE4_COL[l],
               hatch=None if l.endswith("parent") else "////", lw=0.6, label=lab) for l, lab in LINES4]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0),
               columnspacing=1.2)


PK_LAYOUT = "rows"           # b: "rows" = Supp Fig 8b layout (rows WT / +dim2; parent light, evolved dark, group
                             # colours); "lines" = the four lines side by side


PK_YMAX = 100                # b: fixed y axis (0 - PK_YMAX %) for every panel; None = shared per mark


def _cld(items, q):
    """compact letter display: items (ordered), q = {frozenset(pair): BH P}; pairs not tested count as n.s."""
    def ok(sub):
        return all(q.get(frozenset(p), 1.0) >= 0.05 for p in combinations(sub, 2))
    cl = []
    for size in range(len(items), 0, -1):
        for sub in combinations(items, size):
            if ok(sub) and not any(set(sub) <= set(c) for c in cl):
                cl.append(sub)
    cl.sort(key=lambda c: min(items.index(i) for i in c))
    lab = {i: "" for i in items}
    for k, c in enumerate(cl):
        for i in c:
            lab[i] += chr(ord("a") + k)
    return lab


def _pk_metric():
    if PK_METRIC == "auto":
        return "all_bp" if PK_READS == "all" else "mappable_bp"
    return PK_METRIC


def panel_bodypeaks_rows(fig):
    """S12b-style: % of the (mappable) TE body in consensus peaks; rows = WT / +dim2, columns = marks; per group parent
    (light) and evolved (dark), mean +- SE; y shared per mark; letters = groups within each line (PK_TEST, BH),
    parent letters grey, evolved letters black."""
    if not _ok(fig, "pk4"):
        return
    kg, kp = ("pk4_all", "pk4pw_all") if PK_READS == "all" else ("pk4", "pk4pw")
    if not _ok(fig, kg):
        return
    G = pd.read_csv(src(kg), sep="\t")
    pg = pd.read_csv(src(kp), sep="\t") if os.path.exists(src(kp)) else pd.DataFrame()
    if "metric" in G.columns:
        G = G[G.metric == _pk_metric()]
    if len(pg) and "metric" in pg.columns:
        pg = pg[pg.metric == _pk_metric()].copy()
    if PK_TEST is None:
        pg = pd.DataFrame()
    elif PK_TEST == "perm" and len(pg) and "P_perm_mean_BH" in pg.columns:
        pg["P_stratified_BH"] = pg["P_pairwise_MWU_BH"] = pg["P_perm_mean_BH"]
    pairs = [("WT", "IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"), ("+dim2", "IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")]
    bw = 0.36
    ax_m, top_m = {m: [] for m in MARKS}, {m: 0 for m in MARKS}
    kch = "pkch_all" if PK_READS == "all" else "pkch"
    chg = pd.read_csv(src(kch), sep="\t") if os.path.exists(src(kch)) else pd.DataFrame()
    if len(chg) and "metric" in chg.columns:
        chg = chg[chg.metric == _pk_metric()]
    for r_, (gt, par_l, ev_l) in enumerate(pairs):
        groups = [(g, l) for g, l in GROUPS4 if not (g == "new insertion" and gt == "+dim2")]
        kpan = "pkpan_all" if PK_READS == "all" else "pkpan"
        pan = pd.read_csv(src(kpan), sep="\t") if (PK_TEST and os.path.exists(src(kpan))) else pd.DataFrame()
        lts = {}
        for m in MARKS:
            bars = [(ln, g) for ln in (par_l, ev_l) for g, _ in groups
                    if len(G[(G.line == ln) & (G.group == g) & (G.mark == m)])]
            q = pan[(pan.genotype == gt) & (pan.mark == m) & (pan.metric == _pk_metric())] if len(pan) else pan
            qd = {frozenset([(r.line_a, r.group_a), (r.line_b, r.group_b)]): r.P_BH for r in q.itertuples()}
            lts[m] = _cld(bars, qd) if len(qd) else {}
        for k, m in enumerate(MARKS):
            colw = (AX4_W - 2 * 0.045) / 3        # same x geometry as panel a
            # 0.14 at the bottom leaves room for the rotated tick labels of the lower row
            ax = fig.add_axes([AX4_L + k * (colw + 0.045), 0.64 - r_ * 0.50, colw, 0.23])
            for i, (g, _) in enumerate(groups):
                for j, (ln, alpha, lc) in enumerate(((par_l, 0.4, "#8a8a8a"), (ev_l, 1.0, "black"))):
                    r = G[(G.line == ln) & (G.group == g) & (G.mark == m)]
                    if not len(r):
                        continue
                    r = r.iloc[0]
                    x = i + (j - 0.5) * bw
                    ax.bar(x, r["mean"], bw * 0.95, color=GROUP4_COL[g], alpha=alpha, lw=0)
                    if np.isfinite(r.se):
                        ax.errorbar(x, r["mean"], yerr=r.se, color="black", lw=0.5, capsize=0)
                    top_m[m] = max(top_m[m], r["mean"] + (r.se if np.isfinite(r.se) else 0))
                    lt = lts[m].get((ln, g))
                    if lt:
                        ax.text(x, 1.0, lt, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                                fontsize=FS_XS, color="black", fontweight="bold")
            if len(chg):          # BH P above the bars: paired Wilcoxon (top), change vs matched TEs (bottom)
                cm_ = chg[(chg.genotype == gt) & (chg.mark == m)].set_index("group")
                for i, (g, _) in enumerate(groups):
                    if g not in cm_.index:
                        continue
                    lab = _pnum(cm_.loc[g, "P_paired_wilcoxon_BH"])
                    if g != "other TEs":
                        lab += f"\n{_pnum(cm_.loc[g, 'P_change_vs_matched_MWU_BH'])}"
                    ax.text(i, 1.01, lab, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                            fontsize=FS_XS - 0.5, linespacing=0.9)
            ax.set_xticks(range(len(groups)), [l for _, l in groups], rotation=30, ha="right", fontsize=FS_XS - 0.5)
            for (g, _), t in zip(groups, ax.get_xticklabels()):
                t.set_color(GROUP4_COL[g])
            ax.set_xlim(-0.6, len(groups) - 0.4)
            ax.tick_params(labelsize=FS_XS)
            ax.set_title(f"{gt} {m}", fontsize=FS_XS, pad=9)
            if k == 0:
                ax.set_ylabel(("% of the mappable TE body" if _pk_metric() == "mappable_bp" else "% of the TE body") +
                              "\nin consensus peaks", fontsize=FS_XS)
            _clean(ax)
            ax_m[m].append(ax)
    for m in MARKS:
        for ax in ax_m[m]:
            ax.set_ylim(0, PK_YMAX if PK_YMAX else max(top_m[m] * 1.08, 1))
    lx = AX4_L + AX4_W + 0.015                 # same x as the panel a legend
    hdr = lambda t: Line2D([], [], linestyle="none", marker="", label=t)   # noqa: E731
    handles = [hdr("parent")] + [Patch(facecolor=GROUP4_COL[g], alpha=0.4, label=l)
                                 for g, l in GROUPS4] + \
              [hdr(" "), hdr("evolved")] + [Patch(facecolor=GROUP4_COL[g], alpha=1.0, label=l)
                                            for g, l in GROUPS4]
    lg = fig.legend(handles=handles, loc="center left", bbox_to_anchor=(lx, 0.5), frameon=False,
                    fontsize=FS_XS - 0.5, labelspacing=0.3, handlelength=1.2, handletextpad=0.6)
    lg._legend_box.align = "left"
    for t in lg.get_texts():
        if t.get_text() in ("parent", "evolved"):
            t.set_fontweight("bold")


ANCOVA_XLAB = "coefficient vs {ref}"      # shared wording for every ANCOVA x axis
ANCOVA_XLIM = None           # shared x range of every ANCOVA panel (Supp Fig 8c, Supp Fig 9);
                             # None = the widest CI of that panel. Set a number to standardise.
MARKED_ON_PAGE = False       # True: % of copies marked as panel c (body ANCOVA -> d)


def panel_marked_rows(fig):
    """% of copies marked (>= 50 % of the body in consensus peaks; unique reads: of the mappable bp, all reads: of all
    bp; CHIP_12), Supp Fig 8b layout (rows WT / +dim2; parent light, evolved dark), Wilson 95 % CI, y 0-100 %;
    letters = all bars of a panel compared (same copies parent vs evolved: exact McNemar; otherwise Fisher's exact;
    BH per panel)."""
    kg, kp = ("mk_a", "mkpan_a") if PK_READS == "all" else ("mk_u", "mkpan_u")
    if not _ok(fig, kg):
        return
    G = pd.read_csv(src(kg), sep="\t")
    pan = pd.read_csv(src(kp), sep="\t") if os.path.exists(src(kp)) else pd.DataFrame()
    pairs = [("WT", "IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"), ("+dim2", "IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")]
    bw = 0.36
    for r_, (gt, par_l, ev_l) in enumerate(pairs):
        groups = [(g, l) for g, l in GROUPS4 if not (g == "new insertion" and gt == "+dim2")]
        for k, m in enumerate(MARKS):
            bars = [(ln, g) for ln in (par_l, ev_l) for g, _ in groups
                    if len(G[(G.line == ln) & (G.group == g) & (G.mark == m)])]
            q = pan[(pan.genotype == gt) & (pan.mark == m)] if len(pan) else pan
            qd = {frozenset([(r.line_a, r.group_a), (r.line_b, r.group_b)]): r.P_BH for r in q.itertuples()}
            lt = _cld(bars, qd) if len(qd) else {}
            ax = fig.add_axes([0.08 + k * 0.32, 0.6 - r_ * 0.46, 0.26, 0.27])
            for i, (g, _) in enumerate(groups):
                for j, (ln, alpha) in enumerate(((par_l, 0.4), (ev_l, 1.0))):
                    r = G[(G.line == ln) & (G.group == g) & (G.mark == m)]
                    if not len(r):
                        continue
                    r = r.iloc[0]
                    x = i + (j - 0.5) * bw
                    ax.bar(x, r.pct_marked, bw * 0.95, color=GROUP4_COL[g], alpha=alpha, lw=0)
                    ax.errorbar(x, r.pct_marked, yerr=[[r.pct_marked - r.ci_lo], [r.ci_hi - r.pct_marked]],
                                fmt="none", ecolor="black", elinewidth=0.5)
                    if lt.get((ln, g)):
                        ax.text(x, 1.0, lt[(ln, g)], transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                                fontsize=FS_XS, color="black", fontweight="bold")
            ax.set_ylim(0, 100)
            ax.set_xticks(range(len(groups)), [l for _, l in groups], rotation=30, ha="right", fontsize=FS_XS - 0.5)
            for (g, _), t in zip(groups, ax.get_xticklabels()):
                t.set_color(GROUP4_COL[g])
            ax.set_xlim(-0.6, len(groups) - 0.4)
            ax.tick_params(labelsize=FS_XS)
            ax.set_title(f"{gt} {m}", fontsize=FS_XS, pad=9)
            if k == 0:
                ax.set_ylabel("% of copies marked", fontsize=FS_XS)
            _clean(ax)
    fig.text(0.99, 0.995, "copy marked = ≥ 50 % of its " + ("mappable " if PK_READS == "unique" else "") + "body in "
             "consensus peaks (" + ("all reads, incl. multimappers" if PK_READS == "all" else "unique reads") +
             "); parent (light) vs evolved (dark), Wilson 95 % CI; letters: all bars of a panel compared (same copies "
             "parent vs evolved: exact McNemar; otherwise Fisher's exact; BH per panel)", ha="right", va="top",
             fontsize=FS_XS - 1, color="#555555")


def panel_bodypeaks_any(fig):
    (panel_bodypeaks_rows if PK_LAYOUT == "rows" else panel_bodypeaks)(fig)


def panel_marked(fig):
    """% of copies marked (>= 50 % of the mappable body in consensus peaks; CHIP_12) per group, the four lines side by
    side, Wilson 95 % CI; letters = groups within each line, Fisher's exact test, BH."""
    if not _ok(fig, "mk4"):
        return
    G = pd.read_csv(src("mk4"), sep="\t")
    pg = pd.read_csv(src("mk4pw"), sep="\t") if os.path.exists(src("mk4pw")) else pd.DataFrame()
    if len(pg):
        pg["P_stratified_BH"] = pg["P_pairwise_MWU_BH"] = pg["P_fisher_BH"]     # letters from Fisher's exact
    bw = 0.19
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.3, 0.27, 0.52])
        for j, (ln, _) in enumerate(LINES4):
            par = ln.endswith("parent")
            gs = [g for g, _ in GROUPS4 if len(G[(G.line == ln) & (G.group == g) & (G.mark == m)])]
            lt = _compact_letters(pg, m, ln, gs) if (len(pg) and len(gs) > 1) else {}
            for i, (g, _) in enumerate(GROUPS4):
                r = G[(G.line == ln) & (G.group == g) & (G.mark == m)]
                if not len(r):
                    continue
                r = r.iloc[0]
                x = i + (j - 1.5) * bw
                ax.bar(x, r.pct_marked, bw * 0.9, facecolor=LINE4_COL[ln] if par else "white",
                       edgecolor=LINE4_COL[ln], hatch=None if par else "////", lw=0.6)
                ax.errorbar(x, r.pct_marked, yerr=[[r.pct_marked - r.ci_lo], [r.ci_hi - r.pct_marked]], fmt="none",
                            ecolor="black", elinewidth=0.45)
                if g in lt:
                    ax.text(x, 1.0, lt[g], transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                            fontsize=FS_XS + 0.5, color=LINE4_COL[ln], fontweight="bold")
        for i in range(1, len(GROUPS4)):
            ax.axvline(i - 0.5, color="#e0e0e0", lw=0.5, zorder=0)
        ax.set_ylim(0, 105)
        ax.set_xticks(range(len(GROUPS4)), [l for _, l in GROUPS4], rotation=35, ha="right", fontsize=FS_XS)
        for (g, _), t in zip(GROUPS4, ax.get_xticklabels()):
            t.set_color(GROUP4_COL[g])
        ax.set_xlim(-0.6, len(GROUPS4) - 0.4)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=8)
        if k == 0:
            ax.set_ylabel("% of copies marked\n(≥ 50 % of the mappable body in peaks)", fontsize=FS_XS)
        else:
            ax.tick_params(labelleft=False)
        _clean(ax)
    h = [Patch(facecolor=LINE4_COL[l] if l.endswith("parent") else "white", edgecolor=LINE4_COL[l],
               hatch=None if l.endswith("parent") else "////", lw=0.6, label=lab) for l, lab in LINES4]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0),
               columnspacing=1.2)
    fig.text(0.07, 0.985, "Wilson 95 % CI; letters (colour = line): groups within each line, Fisher's exact test, BH "
             "(shared letter = n.s.)", fontsize=FS_XS - 0.5, va="top", color="#555555")


def panel_body_ancova(fig):
    """TE body ANCOVA from CHIP_10, drawn with the Supp Fig 8 plotting helper."""
    if not _ok(fig, "banc"):
        return
    d = pd.read_csv(src("banc"), sep="\t")
    it = pd.read_csv(src("bint"), sep="\t") if os.path.exists(src("bint")) else pd.DataFrame()
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    goff = {"WT": 0.15, "+dim2": -0.15}
    col_of = {**GROUP4_COL}
    groups = [(g, l) for g, l in GROUPS4 if g not in ("new insertion", "other TEs")]
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        C_W2, C_GAP, C_SPACE = 0.038, 0.008, 0.053   # WT-vs-dim2 column, inner gap, gap between marks
        C_W1 = (AX4_W - 2 * C_SPACE - 3 * (C_GAP + C_W2)) / 3        # coefficient axis
        C_PITCH = C_W1 + C_GAP + C_W2 + C_SPACE      # last column ends at AX4_L + AX4_W
        ax = fig.add_axes([AX4_L + k * C_PITCH, 0.3, C_W1, 0.52])
        for i, (g, _) in enumerate(groups):
            y0 = len(groups) - 1 - i
            for gt in ("WT", "+dim2"):
                r = d[(d.genotype == gt) & (d.mark == m) & (d.term == g)]
                if not len(r):
                    continue
                r = r.iloc[0]
                y = y0 + goff[gt]
                ax.plot([r.ci_lo, r.ci_hi], [y, y], color=gcol[gt], lw=0.7)
                ax.scatter(r.coef, y, marker="o", s=6, color=gcol[gt], edgecolor="black",
                           lw=0.4, zorder=3)
                st = _stars4(r.P_BH)
                if st != "n.s.":
                    ax.text(r.ci_hi, y, " " + st, ha="left", va="center", fontsize=FS_XS - 0.5, 
                            color=gcol[gt], fontweight="bold")
                lims += [r.ci_lo, r.ci_hi]
        ax.axvline(0, color="#4d4d4d", lw=0.6, ls="--")
        ax.set_ylim(-0.6, len(groups) - 0.4)
        ax.set_yticks(range(len(groups))[::-1], [l for _, l in groups] if k == 0 else [], fontsize=FS_XS)
        for (g, _), t in zip(groups, ax.get_yticklabels()):
            t.set_color(col_of.get(g, "#4d4d4d"))
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=8)
        ax.set_xlabel(ANCOVA_XLAB.format(ref="matched TEs"), fontsize=FS_XS)
        _clean(ax)
        axes.append(ax)
        
        ax2 = fig.add_axes([AX4_L + k * C_PITCH + C_W1 + C_GAP, 0.3, C_W2, 0.52])
        for i, (g, _) in enumerate(groups):
            y0 = len(groups) - 1 - i
            if len(it):
                int_r = it[(it.mark == m) & (it.group == g)]
                if len(int_r):
                    int_r = int_r.iloc[0]
                    st = _stars4(int_r.P_BH)
                    ax2.text(0.5, y0, st, transform=ax2.transData, ha="center", va="center", fontsize=FS_XS,
                            fontweight="bold" if st != "n.s." else "normal")
        ax2.set_xlim(0, 1)
        ax2.set_ylim(-0.6, len(groups) - 0.4)
        ax2.set_xticks([])
        ax2.set_yticks([])
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)
        ax2.spines["bottom"].set_visible(False)
        ax2.spines["left"].set_visible(False)
        ax2.text(0.5, len(groups) - 0.45, "WT vs\n+dim2", transform=ax2.transData, ha="center",
                 va="bottom", fontsize=FS_XS - 1, fontweight="bold", linespacing=0.95)
    L = ANCOVA_XLIM or (max(abs(v) for v in lims if np.isfinite(v)) * 1.25 if lims else None)
    if L:
        for ax in axes:
            ax.set_xlim(-L, L)
    h = [Line2D([], [], ls="", marker="o", color=gcol[gt], markeredgecolor="black", markeredgewidth=0.3,
                markersize=3, label=lab) for gt, lab in (("WT", "WT"), ("+dim2", "+dim2"))]
    lg = fig.legend(handles=h, loc="center left", bbox_to_anchor=(AX4_L + AX4_W + 0.015, 0.56),
                    frameon=False, fontsize=FS_XS, title="genotype", title_fontsize=FS_XS,
                    labelspacing=0.35, handlelength=1.2)
    lg._legend_box.align = "left"


PANELS = {"a": (panel_map4, (PAGE_W, ROW_H4["a"])),
          "b": (panel_bodypeaks_any, (PAGE_W, 100 if PK_LAYOUT == "rows" else ROW_H4["b"])),
          "c": (panel_body_ancova, (PAGE_W, ROW_H4["d"]))}
ROWS = [("a", "a"), ("b", "b"), ("c", "c")]
if MARKED_ON_PAGE:
    FILES["banc"], FILES["bint"] = "SuppFig7d_body_ancova.tsv", "SuppFig7d_body_interaction.tsv"
    PANELS = {"a": PANELS["a"], "b": PANELS["b"], "c": (panel_marked_rows, (PAGE_W, 84)), "d": PANELS["c"]}
    ROWS = [("a", "a"), ("b", "b"), ("c", "c"), ("d", "d")]
EXTRA = {"old_a": (panel_a, (W_A, ROW_H["ab"])), "old_b": (panel_b, (PAGE_W - W_A, ROW_H["ab"])),
         "old_c": (panel_c, (PAGE_W, ROW_H["c"])),           # previous layout (parents only), not in the page
         "parent_body": (panel_parent_body, (PAGE_W, 110)),
         "b_bars": (panel_body4_bar, (PAGE_W, 180)),
         "zboxes": (panel_body4, (PAGE_W, ROW_H4["c"])),
         "marked_lines_old": (panel_marked, (PAGE_W, ROW_H4["b"])),
         "marked": (panel_marked_rows, (PAGE_W, 84)),
         "b_lines": (panel_bodypeaks, (PAGE_W, ROW_H4["b"]))}     # b with the four lines side by side     # % of copies marked (removed from the page)       # z-score boxes (removed from the page)             # b as median bars (alternative)


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, (w, h) = {**PANELS, **EXTRA}[p]
    fig = plt.figure(figsize=(w * MM, h * MM))
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_page(name=FIG):
    hts = [PANELS[r][1][1] for r, _ in ROWS]
    fig = plt.figure(figsize=(PAGE_W * MM, sum(hts) * MM))
    rows = fig.subfigures(len(ROWS), 1, height_ratios=hts, hspace=0.0)
    for sf_row, (_, labs) in zip(rows, ROWS):
        subs = sf_row.subfigures(1, len(labs), width_ratios=[PANELS[l][1][0] for l in labs], wspace=0.0) \
            if len(labs) > 1 else [sf_row]
        for sfig, lab in zip(np.atleast_1d(subs), labs):
            PANELS[lab][0](sfig)
            sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    save(fig, name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANELS) + list(EXTRA))
    ap.add_argument("--source-only", action="store_true")
    ap.add_argument("--extra", action="store_true",
                    help="also draw the diagnostic panels that are not on the page")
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
    if a.extra:                       # diagnostics last: one of them
        for p in EXTRA:               # failing must not lose the page
            draw_panel(p)


if __name__ == "__main__":
    sys.exit(main())