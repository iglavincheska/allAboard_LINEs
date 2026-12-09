#!/usr/bin/env python3
"""Figure 3 — where new passenger copies insert and the chromatin of new and old copies

  a  % of the new IPO323 WT insertions (Supp Fig 6 set) in TEs / genes / intergenic, observed vs
     expected for insertions random over the genome (regioneR, mean and 2.5-97.5 %); fold enrichment and P above
  b  z of the observed overlap with each mark vs the permutations: random over the genome and random over TE bp
  c  profiles of the old passenger groups, matched other TEs and new insertions in the four lines (= Supp Fig 13a;
     CHIP_06, genome z)
  d  TE-body level (median, bootstrap CI) of each group in the evolved lines (WT SC2, +dim2 SC1); stars vs the matched
     other TEs of the same line (CHIP_06 IPO323_lines_levels.tsv). The change version (evolved - parent vs matched
     TEs, Supp Fig 13c) is saved as Fig3_extra_d_change.
  e  WT flank change (SC2 - parent) vs distance from the junction, random TE junctions as the band, plus the TE body
     of the old copies (left; CHIP_04, genome z)
  f  flank ANCOVA (after ~ before + group), 0.25-2.5 kb (circles) and 2.5-5 kb (triangles), every group vs the matched
     other-TE edges (lib_match: compartment, length, flank TE content), random TE junctions as a row; WT and +dim2
Extras (not in the page): Fig3_extra_body (WT SC2 body bars), Fig3_extra_sc2profile (WT SC2 profiles).
Usage:  python Fig3.py  |  python Fig3.py --panel c  |  python Fig3.py --source-only
Upstream: INS_01 (out/INS), CHIP_04, CHIP_05, CHIP_06 (out/CHIP); imports SuppFig8.py and figure_helpers.py.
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
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style
from figure_helpers import PROFILE_MIN_N, clean_axes as _clean, plot_four_line_profiles

FIG = "Fig3"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "CHIP")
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
E_H = 62
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
E_GROUPS = [("new insertion", "new insertions"), ("passenger: not expressed", "not expressed"),
            ("passenger: expressed, 5mC gain", "expressed, 5mC gain"),
            ("passenger: expressed, no 5mC gain", "expressed, no gain"), ("other TEs", "other TEs (matched)")]
GROUP_COL = {"new insertion": style.sig(14), "passenger: not expressed": style.sig(3),
             "passenger: expressed, 5mC gain": style.sig(6), "passenger: expressed, no 5mC gain": style.sig(13),
             "other TEs": "#9a9a9a"}
E_STYLE = "bar"               # "box": per-copy box plots (unique reads filled, all reads dashed next to it, points)
                              # "bar": median / mean +- CI bars (E_STAT) with the all-read overlay
E_STAT = "median"             # bar version: "median" (bootstrap 95 % CI) or "mean" (95 % CI)
E_POINTS_MAX = 150            # box version: at most this many jittered points per box (random subset, seed 3)
LETTER_P = "P_stratified_BH"  # or "P_pairwise_MWU_BH"
YLAB = "log2(ChIP / input), body"

F_H = 62
F_MIN_N = 10                  # f: bins with fewer copies carrying a value are not drawn (new insertions, unique reads)
FILES = {"groups": "Fig3e_groups.tsv", "pairwise": "Fig3e_pairwise.tsv", "feat": "Fig3e_per_copy.tsv",
         "prof": "Fig3f_profiles.tsv"}
UPSTREAM = {"groups": "IPO323_SC2_body_groups.tsv", "pairwise": "IPO323_SC2_body_pairwise.tsv",
            "feat": "IPO323_SC2_body_per_feature.tsv", "prof": "IPO323_SC2_profiles.tsv"}


def src(k):
    return os.path.join(SRC, FILES[k])


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in UPSTREAM.items():
        p = os.path.join(IN, f)
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t")
            if k == "feat":                                    # only the plotted copies
                plot_grp = np.where(d.get("other_TE_matched", False) == True, "other TEs",
                                    np.where(d.group == "other TEs", None, d.group))
                d = d.assign(plot_group=plot_grp)
                d = d[d.plot_group.isin([g for g, _ in E_GROUPS])]
                d = d[["copy", "chrom", "start", "end", "length", "plot_group", "compartment"] +
                      [c for c in d.columns if c.split("_")[0] in MARKS] +
                      [c for c in d.columns if c.startswith("frac_bp_with_input")]]
            d.to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run CHIP_05)")
    print(f"Source data -> {SRC}")


def _ok(fig, k):
    if not os.path.exists(src(k)):
        fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")
        return False
    return True


def _letters(pw, mark, groups):
    rows = pw[pw.mark == mark]
    col = LETTER_P if LETTER_P in rows.columns else "P_pairwise_MWU_BH"
    q = {frozenset((r.group_a, r.group_b)): getattr(r, col) for r in rows.itertuples()}

    def compatible(sub):
        return all(q.get(frozenset(p), np.nan) >= 0.05 for p in combinations(sub, 2))

    cl = []
    for k in range(1, len(groups) + 1):
        for sub in combinations(groups, k):
            if compatible(sub) and not any(compatible(sub + (g,)) for g in groups if g not in sub):
                cl.append(sub)
    cl.sort(key=lambda c: min(groups.index(g) for g in c))
    lab = {g: "" for g in groups}
    for i, c in enumerate(cl):
        for g in c:
            lab[g] += chr(ord("a") + i)
    return lab


def panel_e(fig):
    if E_STYLE == "box":
        return panel_e_box(fig)
    return panel_e_bar(fig)


def panel_e_box(fig):
    if not _ok(fig, "feat") or not _ok(fig, "pairwise"):
        return
    d = pd.read_csv(src("feat"), sep="\t")
    pw = pd.read_csv(src("pairwise"), sep="\t")
    gs = [g for g, _ in E_GROUPS]
    rng = np.random.default_rng(3)
    bw = 0.34
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.3, 0.26, 0.45])
        let = _letters(pw, m, gs)
        allv, nn = [], []
        for i, (g, _) in enumerate(E_GROUPS):
            q = d[d.plot_group == g]
            for j, (col, ls, fill) in enumerate(((m, "-", True), (f"{m}_all", "--", False))):
                if col not in q.columns:
                    continue
                v = q[col].dropna().to_numpy()
                if not len(v):
                    continue
                x = i + (j - 0.5) * bw * 1.05
                b = ax.boxplot(v, positions=[x], widths=bw, showfliers=False, patch_artist=True,
                               medianprops={"color": "black", "linewidth": 0.9},
                               whiskerprops={"linewidth": 0.5, "linestyle": ls, "color": "#333333"},
                               capprops={"linewidth": 0.5, "color": "#333333"},
                               boxprops={"linewidth": 0.6, "linestyle": ls, "edgecolor": style.COL_MINUS if fill else "#555555"})
                b["boxes"][0].set_facecolor(GROUP_COL[g] if fill else "white")
                if fill:
                    show = v if len(v) <= E_POINTS_MAX else rng.choice(v, E_POINTS_MAX, replace=False)
                    ax.scatter(x + rng.uniform(-bw * 0.3, bw * 0.3, len(show)), show, s=1.2, color="black",
                               lw=0, alpha=0.45, zorder=3)
                wl = [ln.get_ydata() for ln in b["whiskers"]]
                allv.append([np.min(wl), np.max(wl)])
            ax.text(i, 0.93, let[g], transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS,
                    color="#333333")
            nn.append(len(q))
        if allv:
            lo, hi = np.min(allv), np.max(allv)
            span = hi - lo
            ax.set_ylim(lo - span * 0.05, hi + span * 0.15)
        ax.axhline(0, color="grey", lw=0.4)
        ax.set_xticks(range(len(E_GROUPS)), [f"{l} ({n})" for (_, l), n in zip(E_GROUPS, nn)], fontsize=FS_XS,
                      rotation=40, ha="right")
        ax.set_xlim(-0.6, len(E_GROUPS) - 0.4)
        for (g, _), t in zip(E_GROUPS, ax.get_xticklabels()):
            t.set_color(GROUP_COL[g] if g != "other TEs" else "#555555")
        ax.set_title(m, fontsize=FS_S, pad=10)
        if k == 0:
            ax.set_ylabel(YLAB, fontsize=FS_S)
        _clean(ax)
    h = [Patch(facecolor="#bbbbbb", edgecolor=style.COL_MINUS, label="unique reads"),
         Patch(facecolor="white", edgecolor="#555555", linestyle="--", label="all reads")]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.93))
    fig.text(0.07, 0.97, "IPO323 WT 18C R3 SC2 (own assembly); per-copy body log2(ChIP / input) (box: IQR, whiskers "
             "1.5 × IQR, points: copies; n in brackets); letters: unique reads, " +
             ("van Elteren (core / accessory strata)" if LETTER_P == "P_stratified_BH" else "Mann–Whitney U") +
             ", BH", fontsize=FS_XS, va="top", color="#555555")


def panel_e_bar(fig):
    if not _ok(fig, "groups") or not _ok(fig, "pairwise"):
        return
    s = pd.read_csv(src("groups"), sep="\t")
    pw = pd.read_csv(src("pairwise"), sep="\t")
    gs = [g for g, _ in E_GROUPS]
    axes, all_lims = [], []
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.3, 0.26, 0.45])
        let = _letters(pw, m, gs)
        lims = []
        for i, (g, _) in enumerate(E_GROUPS):
            r = s[(s.group == g) & (s.mark == m)]
            if not len(r):
                continue
            r = r.iloc[0]
            pre = "median" if E_STAT == "median" else "mean"
            ci = "median_ci95" if E_STAT == "median" else "ci95"
            mv, lo, hi = r[pre], r[f"{ci}_low"], r[f"{ci}_high"]
            amv, alo, ahi = r[f"all_{pre}"], r[f"all_{ci}_low"], r[f"all_{ci}_high"]
            ax.bar(i, mv, 0.62, color=GROUP_COL[g], edgecolor=style.COL_MINUS, lw=0.8)
            if np.isfinite(lo):
                ax.errorbar(i, mv, yerr=[[mv - lo], [hi - mv]], fmt="none", ecolor="black", elinewidth=0.5)
            ax.bar(i, amv, 0.62 * 0.68, color=GROUP_COL[g], alpha=0.22, edgecolor="#333333", linestyle="--",
                   linewidth=0.8, zorder=4)
            if np.isfinite(alo):
                ax.errorbar(i, amv, yerr=[[amv - alo], [ahi - amv]], fmt="none", ecolor="#333333", elinewidth=0.45,
                            capsize=1, alpha=0.65, zorder=5)
            lims += [v for v in (mv, lo, hi, amv, alo, ahi) if np.isfinite(v)]
            ax.text(i, 0.91, let[g], transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS,
                    color="#333333")
            nl = f"n={int(r.n)}" + (f"\n({int(r.all_n)} all)" if r.all_n != r.n and g == "new insertion" else "")
            ax.text(i, 0.0, nl, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    fontsize=FS_XS, color="#555555", linespacing=0.9)
        all_lims += lims
        axes.append(ax)
        ax.axhline(0, color="black", lw=0.5)
        ax.set_xticks(range(len(E_GROUPS)), [l for _, l in E_GROUPS], fontsize=FS_XS, rotation=40, ha="right")
        for (g, _), t in zip(E_GROUPS, ax.get_xticklabels()):
            t.set_color(GROUP_COL[g] if g != "other TEs" else "#555555")
        ax.set_title(m, fontsize=FS_S, pad=14)
        if k == 0:
            ax.set_ylabel(f"{YLAB} ({E_STAT})", fontsize=FS_S)
        else:
            ax.tick_params(labelleft=False)
        _clean(ax)
    if all_lims:                                               # shared y axis, symmetric around 0
        L = max(abs(v) for v in all_lims) * 1.35               # room for the letters above the tallest bar
        for ax in axes:
            ax.set_ylim(-L, L)
    h = [Patch(facecolor="#bbbbbb", edgecolor=style.COL_MINUS, label="unique reads"),
         Patch(facecolor="#bbbbbb", edgecolor="#333333", linestyle="--", alpha=0.22, label="all-read overlay")]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.93))
    fig.text(0.07, 0.97, "IPO323 WT 18C R3 SC2 (own assembly); " +
             ("median ± bootstrap 95 % CI" if E_STAT == "median" else "mean ± 95 % CI") +
             "; letters: unique reads, " + ("van Elteren (core / accessory strata)" if LETTER_P == "P_stratified_BH"
                                            else "Mann–Whitney U") + ", BH; all copies; body = mean over bp with input reads",
             fontsize=FS_XS, va="top", color="#555555")


def panel_f_sc2(fig):
    if not _ok(fig, "prof"):
        return
    d = pd.read_csv(src("prof"), sep="\t")
    d["xp"] = np.where(d.region == "up", (d.x + 2000) / 2000, np.where(d.region == "body", 1 + d.x, 2 + d.x / 2000))
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.3, 0.26, 0.56])
        for g, _ in E_GROUPS:
            col = GROUP_COL[g]
            for rt, alpha_l, alpha_f, lw in (("all", 0.35, 0.07, 0.8), ("unique", 1.0, 0.15, 1.0)):
                x = d[(d.mark == m) & (d["set"] == g) & (d.read_type == rt)].sort_values("xp")
                y = x["mean"].where(x.n >= F_MIN_N)
                e = x.se.where(x.n >= F_MIN_N)
                ax.fill_between(x.xp, y - e, y + e, color=col, alpha=alpha_f, lw=0)
                ax.plot(x.xp, y, color=col, lw=lw, alpha=alpha_l)
        ax.axvline(1, color="grey", lw=0.4, ls=":")
        ax.axvline(2, color="grey", lw=0.4, ls=":")
        ax.axhline(0, color="grey", lw=0.4)
        ax.set_xticks([0, 1, 2, 3], ["-2 kb", "start", "end", "+2 kb"], fontsize=FS_XS)
        ax.tick_params(labelsize=FS_XS)
        ax.set_xlim(0, 3)
        ax.set_title(m, fontsize=FS_S, pad=3)
        if k == 0:
            ax.set_ylabel("log2(ChIP / input)", fontsize=FS_S)
        _clean(ax)
    nn = d[(d.read_type == "unique")].groupby("set").n_copies.max()
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=GROUP_COL[g], lw=1.2, label=f"{lab} (n = {int(nn.get(g, 0))})") for g, lab in E_GROUPS] + \
        [Line2D([], [], color="black", lw=1, label="unique reads"),
         Line2D([], [], color="black", lw=1, alpha=0.35, label="all reads")]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.5, 0.0),
               columnspacing=1.0, handlelength=1.6)
    fig.text(0.07, 0.97, f"IPO323 WT 18C R3 SC2 (own assembly); mean ± SE over copies; per copy and bin the mean over "
             f"bp with input reads; bins with < {F_MIN_N} copies not drawn", fontsize=FS_XS, va="top",
             color="#555555")


# ---- Fig 3 page panels ----------------------------------------------------------------------------------------
import SuppFig8 as S8                       # noqa: E402  (flank panels, reused with Fig 3 source files)

INS_DIR = os.path.join(LOCAL_OUT, "INS")
COL_OBS, COL_GENOME, COL_TE = style.sig(14), "#b0b0b0", style.sig(12)       # as Supp Fig 6
A_CATS = [("genome", "TE", "TE"), ("genome", "gene", "gene"), ("genome", "intergenic", "intergenic")]
OTHER = "other TEs"
NEW_G, RANDOM_G = "new insertion", "random TE junction"
OLD_G = [("passenger: not expressed", "old: not expressed"), ("passenger: expressed, 5mC gain", "old: expressed, 5mC gain"),
         ("passenger: expressed, no 5mC gain", "old: expressed, no gain")]
E_GROUPS_FL = [(NEW_G, "new insertions")] + OLD_G[::-1] + [("other TEs", "matched TEs"),
                                                            (RANDOM_G, "random TE junctions")]
E_BODY_X = -0.55             # x position (kb axis) of the TE-body point in e
F_FLANKS = [("0.25-2.5kb", "o", "0.25–2.5 kb"), ("2.5-5kb", "^", "2.5–5 kb")]
PAGE_FILES = {   # key -> (Fig 3 source file, upstream file in local/out)
    "perm": ("Fig3ab_permtests.tsv", os.path.join(INS_DIR, "INS_permtests.tsv")),
    "sites": ("Fig3a_sites.tsv", os.path.join(INS_DIR, "INS_sites.tsv")),
    "prof13": ("Fig3c_profiles.tsv", os.path.join(IN, "IPO323_lines_profiles.tsv")),
    "did": ("Fig3d_vs_otherTEs.tsv", os.path.join(IN, "IPO323_lines_vs_otherTEs.tsv")),
    "lev": ("Fig3d_levels.tsv", os.path.join(IN, "IPO323_lines_levels.tsv")),
    "win": ("Fig3d_flank_windows_z.tsv", os.path.join(IN, "IPO323_flank_windows.tsv")),
    "anc": ("Fig3f_flank_ancova.tsv", os.path.join(IN, "IPO323_flank_ancova.tsv")),
    "int": ("Fig3f_flank_interaction.tsv", os.path.join(IN, "IPO323_flank_interaction.tsv")),
    "l1": ("Fig3d_SC2_levels.tsv", os.path.join(IN, "IPO323_SC2_levels.tsv")),
    "win_gm": ("Fig3d_flank_windows_gmean.tsv", os.path.join(IN, "IPO323_flank_windows_gmean.tsv")),
    "rob": ("Fig3e_flank_robust.tsv", os.path.join(IN, "IPO323_flank_robust.tsv")),
    "sites_fl": ("Fig3e_flank_sites.tsv", os.path.join(IN, "IPO323_flank_sites.tsv")),   # e (hl): bootstrap CI
    "loc_tr": ("Fig3c_locus_tracks.tsv", os.path.join(IN, "IPO323_locus_tracks.tsv")),
    "loc_ft": ("Fig3c_locus_features.tsv", os.path.join(IN, "IPO323_locus_features.tsv")),
    "loc_ch": ("Fig3c_locus_choice.tsv", os.path.join(IN, "IPO323_locus_choice.tsv")),
}
W_AB = 44                    # a / b: square panels (W_AB x W_AB mm), stacked left of c (< 1/4 of the width)
PAGE_ROW_H = {"abc": 2 * W_AB, "d": 80}                         # mm
E_SRC = "win"                # d: "win" (genome z, as every test; CHIP_04 IPO323_flank_windows.tsv) or "win_gm"
                             # (log2 ratio - genome-wide mean, IPO323_flank_windows_gmean.tsv; kept as source data)
E_LAYOUT = "bottom"          # d: "bottom" (narrow d, legend below; room for e on the right) or "side" (full width,
                             # legend in a column on the right; used by Supp Fig 8e)
E_GEOM = {"side": dict(L=0.09, STEP=0.215, W=0.185, rows=(0.56, 0.13), hh=0.34),
          "bottom": dict(L=0.11, STEP=0.30, W=0.26, rows=(0.61, 0.30), hh=0.27)}
W_SIDE = 46                  # mm: width of e (right of d)
D_SIDE = "frac"              # e on the page: "frac" (% of sites above the matched-TE Q75, WT and +dim2; the
                             # reported P is the WT - +dim2 contrast), "hl" (Hodges-Lehmann shift vs the matched
                             # TEs with a 95 % CI) or "int" (WT - +dim2 ANCOVA interaction)
SIDE_MARK, SIDE_FLANK = "H3K27me3", "0.25-2.5kb"
SIDE_P = "raw"               # e: P values printed on the panel, "raw" (unadjusted; the legend must say so, the
#                              panel shows 11 tests) or "BH" (Benjamini-Hochberg, family set by
#                              CHIP_04 ROBUST_BH_WITHIN)
SIDE_GROUPS = [(NEW_G, "new insertions"), ("passenger: expressed, no 5mC gain", "expr., no gain"),
               ("passenger: expressed, 5mC gain", "expr., 5mC gain"), ("passenger: not expressed", "not expressed"),
               (RANDOM_G, "random junctions")]
E_GENOTYPES = ("WT", "+dim2")   # ("WT",) for a WT-only version
D_SHOW_ALL = False              # d: translucent all-read profiles
W_A = 70


def build_page_source():
    os.makedirs(SRC, exist_ok=True)
    for k, (fn, up) in PAGE_FILES.items():
        if os.path.exists(up):
            t = pd.read_csv(up, sep="\t")
            if k == "sites_fl":                 # e (hl): only the per-site values the bootstrap CI needs
                lines = ["IPO323_WT_parent", "IPO323_WT_18C_R3_SC2", "IPO323_dim2_parent",
                         "IPO323_dim2_18C_R2_SC1"]
                keep = ["site", "group"] + [f"{SIDE_MARK}_{ln}_{fl}" for fl, _, _ in F_FLANKS for ln in lines]
                t = t[[c for c in keep if c in t.columns]]
            t.to_csv(os.path.join(SRC, fn), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {up} not found")
    # point the reused panel functions at the Fig 3 source files
    S8.SRC = SRC
    S8.FILES = dict(S8.FILES, win=PAGE_FILES["win"][0], anc=PAGE_FILES["anc"][0])
    S8.GROUP_COL[OTHER] = "#4d4d4d"


def _psrc(k):
    return os.path.join(SRC, PAGE_FILES[k][0])


A_COL = {"TE": style.sig(12), "gene": style.sig(14), "intergenic": style.sig(2)}
B_COL = {"TE": style.sig(12), "genome": "#9a9a9a"}


def panel_a(fig):
    """% of new insertions per feature: observed (filled) vs expected (hatched; random over the genome, regioneR;
    mean and 2.5-97.5 %), fold enrichment and P above the bars."""
    if not os.path.exists(_psrc("perm")):
        fig.text(0.5, 0.5, "INS_permtests.tsv not found (INS_01)", ha="center", fontsize=FS_S, color="grey")
        return
    d = pd.read_csv(_psrc("perm"), sep="\t")
    n = len(pd.read_csv(_psrc("sites"), sep="\t")) if os.path.exists(_psrc("sites")) else np.nan
    ax = fig.add_axes([0.24, 0.2, 0.72, 0.56])
    w = 0.38
    top = 0
    for i, (u, t, lab) in enumerate(A_CATS):
        r = d[(d.universe == u) & (d.test == t)]
        if not len(r):
            continue
        r = r.iloc[0]
        col = A_COL.get(t, "#777777")
        ob, ex, lo, hi = (100 * r.observed / n, 100 * r.perm_mean / n, 100 * r.perm_q025 / n, 100 * r.perm_q975 / n)
        ax.bar(i - w / 2, ob, w, color=col, edgecolor=col, lw=0.6)
        ax.bar(i + w / 2, ex, w, facecolor="white", edgecolor=col, hatch="//////", lw=0.6)
        ax.errorbar(i + w / 2, ex, yerr=[[ex - lo], [hi - ex]], fmt="none", ecolor="black", elinewidth=0.5,
                    capsize=1)
        fe = r.observed / r.perm_mean if r.perm_mean > 0 else np.nan
        ax.text(i, max(ob, hi), f"{fe:.2g}×\n{_pstr(r.P_BH)}", ha="center", va="bottom", fontsize=FS_XS - 0.5,
                linespacing=0.9)                                      # BH-adjusted P (INS_01 P_BH)
        top = max(top, ob, hi)
    ax.set_ylim(0, top * 1.40)
    ax.set_xticks(range(len(A_CATS)), [l for _, _, l in A_CATS], rotation=30, ha="right", fontsize=FS_XS)
    for t_, (_, t, _) in zip(ax.get_xticklabels(), A_CATS):
        t_.set_color(A_COL.get(t, "black"))
    ax.set_ylabel("% of new insertions", fontsize=FS_XS)
    ax.tick_params(labelsize=FS_XS)
    _clean(ax)
    h = [Patch(facecolor="#777777", edgecolor="#777777", lw=0.6, label=f"observed (n = {n})"),
         Patch(facecolor="white", edgecolor="#777777", hatch="//////", lw=0.6,
               label="expected (random;\nmean, 2.5–97.5 %)")]
    fig.legend(handles=h, loc="upper right", ncol=1, frameon=False, fontsize=FS_XS - 0.5, bbox_to_anchor=(0.99, 0.995),
               handlelength=1.4)


def panel_b(fig):
    """z of the observed overlap with each mark vs the permutations: horizontal bars from 0 (grey: random over the
    genome; blue: random over TE bp)."""
    if not os.path.exists(_psrc("perm")):
        return
    d = pd.read_csv(_psrc("perm"), sep="\t")
    ax = fig.add_axes([0.3, 0.22, 0.47, 0.55])          # narrower: the BH P values go in a column on the right
    marks = ["H3K4me2", "H3K9me3", "H3K27me3"]
    zs, bh = [], 0.34
    for i, m in enumerate(marks):
        for u, o in (("genome", bh / 2), ("TE", -bh / 2)):
            r = d[(d.universe == u) & (d.test == m)]
            if not len(r):
                continue
            r = r.iloc[0]
            y = len(marks) - 1 - i + o
            ax.barh(y, r.z, bh, color=B_COL[u], lw=0)
            ax.text(1.04, y, _pstr(r.P_BH), transform=ax.get_yaxis_transform(), ha="left", va="center",
                    fontsize=FS_XS - 0.5, color=B_COL[u], clip_on=False)   # BH-adjusted P (INS_01 P_BH)
            zs.append(r.z)
    for v in (-1.96, 1.96):
        ax.axvline(v, color="grey", lw=0.4, ls=":")
    ax.axvline(0, color="black", lw=0.5)
    if zs:
        L = max(abs(z) for z in zs) * 1.3
        ax.set_xlim(-L, L)
    ax.set_ylim(-0.6, len(marks) - 0.4)
    ax.set_yticks(range(len(marks))[::-1], marks, fontsize=FS_XS)
    ax.set_xlabel("z (obs. vs permutations)", fontsize=FS_XS)
    ax.tick_params(labelsize=FS_XS)
    _clean(ax)
    h = [Patch(facecolor=B_COL["genome"], lw=0, label="random: genome"),
         Patch(facecolor=B_COL["TE"], lw=0, label="random: TE bp")]
    fig.legend(handles=h, loc="upper right", ncol=1, frameon=False, fontsize=FS_XS - 0.5, bbox_to_anchor=(0.99, 0.995),
               handlelength=1.2)


def panel_d_change(fig):
    """body change of each passenger group relative to the matched other TEs; new insertions: level in SC2."""
    if not os.path.exists(_psrc("did")):
        return
    d = pd.read_csv(_psrc("did"), sep="\t")
    rows = [(NEW_G, "new insertions\n(level in SC2)")] + [(g, l.replace("old: ", "")) for g, l in OLD_G]
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.16 + k * 0.28, 0.2, 0.24, 0.52])
        for i, (g, lab) in enumerate(rows):
            for gt in ("WT", "+dim2"):
                r = d[(d.genotype == gt) & (d.group == g) & (d.mark == m)]
                if not len(r):
                    continue
                r = r.iloc[0]
                y = len(rows) - 1 - i + ((0.15 if gt == "WT" else -0.15) if g != NEW_G else 0)
                col = _gcol(NEW_G) if g == NEW_G else gcol[gt]
                ax.plot([r.ci95_low, r.ci95_high], [y, y], color=col, lw=0.8)
                ax.scatter(r.change_vs_otherTEs, y, s=10, color=col, edgecolor="black", lw=0.3, zorder=3)
                st = _stars(r.P_BH)
                if st:
                    ax.text(1.0, y, st, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=FS_XS,
                            color=col)
                lims += [r.ci95_low, r.ci95_high]
        ax.axvline(0, color="grey", lw=0.5)
        ax.set_yticks(range(len(rows))[::-1], [l for _, l in rows] if k == 0 else [], fontsize=FS_XS)
        for (g, _), t in zip(rows, ax.get_yticklabels()):
            t.set_color(_gcol(g))
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=3)
        ax.set_xlabel("Δ passengers − Δ matched TEs", fontsize=FS_XS, labelpad=1)
        _clean(ax)
        axes.append(ax)
    if lims:
        L = max(abs(v) for v in lims if np.isfinite(v)) * 1.1
        for ax in axes:
            ax.set_xlim(-L, L)
    h = [Line2D([], [], ls="", marker="o", color=gcol[gt], markeredgecolor="black", markeredgewidth=0.3,
                markersize=3.5, label=lab) for gt, lab in (("WT", "WT: SC2 − parent"), ("+dim2", "+dim2: SC1 − parent"))] + \
        [Line2D([], [], ls="", marker="o", color=_gcol(NEW_G), markeredgecolor="black", markeredgewidth=0.3,
                markersize=3.5, label="new insertions − matched TEs (WT SC2)")]
    fig.legend(handles=h, loc="upper right", ncol=3, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.94))
    fig.text(0.16, 0.985, "TE body: change of the passenger group − change of the matched other TEs; bootstrap 95 % CI, "
             "BH", fontsize=FS_XS, va="top", color="#555555")


# ---- Fig 3 c-f (three lines of evidence) --------------------------------------------------------------------
AX_L, AX_STEP, AX_W = 0.17, 0.28, 0.23      # shared column geometry of d, e, f (aligned)
C_GROUPS = [(NEW_G, "new insertions")] + OLD_G + [(OTHER, "other TEs (matched)")]
D_GROUPS = [(NEW_G, "new insertions")] + [(g, l.replace("old: ", "")) for g, l in OLD_G] + \
    [(OTHER, "other TEs (matched)"), (RANDOM_G, "random TE junctions"), ("gene", "genes")]
D_COL = {"gene": "#9f5691"}


def _gcol(g):
    return {**GROUP_COL, **S8.GROUP_COL, OTHER: "#4d4d4d", RANDOM_G: "#9a9a9a",
            **D_COL}.get(g, "#555555")


def _pstr(p):
    """BH-adjusted P as printed on a / b: bare value, no "P =" (the legend says what the number is). Permutation
    P values from regioneR are (k + 1) / (n_perm + 1), so a raw P cannot go below 1 / (n_perm + 1); the BH values
    printed here are all above that floor."""
    if not np.isfinite(p):
        return ""
    if p >= 0.1:
        return f"{p:.2f}"
    if p >= 1e-3:
        return f"{p:.3f}"
    e = int(np.floor(np.log10(p)))
    return f"{p / 10 ** e:.1f} × $10^{{{e}}}$"


def _stars(p):
    """* BH P < 0.05, ** < 0.01, *** < 0.001, n.s. otherwise (the same rule in every PART3 figure)."""
    return "" if not np.isfinite(p) else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."


C_LINES = [("IPO323_WT_parent", "WT parent", style.COL_MINUS, "-"),
           ("IPO323_WT_18C_R3_SC2", "WT 18C R3 SC2", style.COL_MINUS, "--"),
           ("IPO323_dim2_parent", "+dim2 parent", style.COL_PLUS, "-"),
           ("IPO323_dim2_18C_R2_SC1", "+dim2 18C R2 SC1", style.COL_PLUS, "--")]
C_GROUPS_P = [(NEW_G, "new insertions")] + [(g, l.replace("old: ", "")) for g, l in OLD_G[::-1]] + \
    [(OTHER, "other TEs (matched)")]
C_SHOW_ALL = True            # translucent all-read (incl. multimapping) profiles


LOC_LINES = [("IPO323_WT_parent", "parent", "#a6a6a6"), ("IPO323_WT_18C_R3_SC2", "SC2", None)]
LOC_LABEL_MIN_BP = 900       # TE copies shorter than this get no family label
LOC_SCALE_KB = 2


def panel_c_locus(fig):
    """example locus (CHIP_07 rule) on the WT parent assembly, genome-browser style: per mark WT parent and WT SC2
    (filled tracks, shared y per mark), TE copies (coloured by group, strand arrows, family) and genes, new insertion
    site(s) as dashed lines."""
    from matplotlib.patches import FancyArrow
    if not os.path.exists(_psrc("loc_tr")):
        fig.text(0.5, 0.5, "IPO323_locus_tracks.tsv not found (CHIP_07)", ha="center", fontsize=FS_S, color="grey")
        return
    t = pd.read_csv(_psrc("loc_tr"), sep="\t")
    f = pd.read_csv(_psrc("loc_ft"), sep="\t", dtype={"family": str})
    f["family"] = f.family.fillna("").str.replace(r"\.0$", "", regex=True)
    a0, b0 = f.win_start.iloc[0], f.win_end.iloc[0]
    ins = f[f.type == "insertion"]
    pick = ins[ins.chosen.astype(str) == "True"]
    chrom = f.chrom.iloc[0]
    lcol = {ln: (c or style.COL_MINUS) for ln, _, c in LOC_LINES}
    L_, W_ = 0.15, 0.83
    hh, g_in, g_out, y = 0.088, 0.006, 0.026, 0.93
    track_axes = []
    for m in MARKS:
        tm = t[(t.mark == m) & t.line.isin([l for l, _, _ in LOC_LINES])]
        lo, hi = np.nanmin(tm.value), np.nanmax(tm.value)
        lo, hi = min(lo, 0), max(hi, 0)
        pad = 0.05 * (hi - lo)
        for j_, (ln, lab, _) in enumerate(LOC_LINES):
            y -= hh + (g_in if j_ else 0)
            ax = fig.add_axes([L_, y, W_, hh])
            x = tm[tm.line == ln].sort_values("start")
            xc = (x.start + x.end).to_numpy() / 2
            ax.fill_between(xc, 0, x.value, step="mid", color=lcol[ln], lw=0)
            ax.axhline(0, color="#d0d0d0", lw=0.3, zorder=0)
            ax.set_xlim(a0, b0)
            ax.set_ylim(lo - pad, hi + pad)
            ax.axis("off")
            ax.text(0.0, 1.0, f"[{lo:.1f} – {hi:.1f}]", transform=ax.transAxes, ha="left", va="top",
                    fontsize=FS_XS - 1.5, color="#777777")
            ax.text(-0.012, 0.5, lab, transform=ax.transAxes, ha="right", va="center", fontsize=FS_XS - 0.5,
                    color=lcol[ln])
            if j_ == 0:
                ax.text(-0.125, -0.04, m, transform=ax.transAxes, ha="center", va="center", fontsize=FS_XS,
                        fontweight="bold", rotation=90)
            track_axes.append(ax)
        y -= g_out
    # TE track
    y -= 0.085
    axt = fig.add_axes([L_, y, W_, 0.085])
    span = b0 - a0
    for r in f[f.type == "TE"].itertuples():
        g = r.group if r.group in (S8.GROUP_COL.keys() | {OTHER}) else OTHER
        w = r.end - r.start
        hl = min(0.012 * span, 0.4 * w)
        st = -1 if r.strand == "-" else 1
        x_ = r.start if st == 1 else r.end
        axt.add_patch(FancyArrow(x_, 0.35, st * w, 0, width=0.32, head_width=0.32, head_length=hl,
                                 length_includes_head=True, color=_gcol(g), lw=0))
        if w >= LOC_LABEL_MIN_BP and r.family:
            axt.text((r.start + r.end) / 2, 0.58, r.family, ha="center", va="bottom", fontsize=FS_XS - 2,
                     color=_gcol(g))
    axt.set_xlim(a0, b0)
    axt.set_ylim(0, 1.05)
    axt.axis("off")
    axt.text(-0.012, 0.35, "TEs", transform=axt.transAxes, ha="right", va="center", fontsize=FS_XS - 0.5)
    # gene track
    y -= 0.055
    axg = fig.add_axes([L_, y, W_, 0.05])
    for r in f[f.type == "gene"].itertuples():
        w = r.end - r.start
        st = -1 if r.strand == "-" else 1
        axg.add_patch(FancyArrow(r.start if st == 1 else r.end, 0.5, st * w, 0, width=0.5, head_width=0.5,
                                 head_length=min(0.012 * span, 0.4 * w), length_includes_head=True,
                                 color=_gcol("gene"), lw=0))
    axg.set_xlim(a0, b0)
    axg.set_ylim(0, 1)
    axg.axis("off")
    axg.text(-0.012, 0.5, "genes", transform=axg.transAxes, ha="right", va="center", fontsize=FS_XS - 0.5)
    # insertion sites through all tracks
    for r in ins.itertuples():
        ch = str(r.chosen) == "True"
        for ax in track_axes + [axt, axg]:
            ax.axvline(r.start, color=_gcol(NEW_G), lw=0.7 if ch else 0.4, ls=(0, (3, 2)), zorder=5)
    if len(pick):
        r = pick.iloc[0]
        top = track_axes[0]
        top.annotate(f"new insertion (family {r.family})", xy=(r.start, top.get_ylim()[1]),
                     xytext=(0, 6), textcoords="offset points", ha="center", va="bottom", fontsize=FS_XS - 0.5,
                     color=_gcol(NEW_G), annotation_clip=False,
                     arrowprops=dict(arrowstyle="-|>", color=_gcol(NEW_G), lw=0.6, mutation_scale=5))
    # scale bar + coordinates
    axs = fig.add_axes([L_, y - 0.05, W_, 0.04])
    axs.set_xlim(a0, b0)
    axs.set_ylim(0, 1)
    axs.axis("off")
    xb = b0 - LOC_SCALE_KB * 1000 - 0.01 * span
    axs.plot([xb, xb + LOC_SCALE_KB * 1000], [0.75, 0.75], color="black", lw=0.8)
    axs.text(xb + LOC_SCALE_KB * 500, 0.55, f"{LOC_SCALE_KB} kb", ha="center", va="top", fontsize=FS_XS - 1)
    axs.text(a0, 0.75, f"{chrom}:{a0 / 1e6:.3f}–{b0 / 1e6:.3f} Mb (WT parent assembly)", ha="left", va="center",
             fontsize=FS_XS - 1, color="#555555")
    # legend
    gl = [(g, l.replace("old: ", "")) for g, l in OLD_G] + [(OTHER, "other TEs"), ("gene", "genes")]
    h = [Patch(facecolor=_gcol(g), lw=0, label=l) for g, l in gl
         if (f.group == g).any() or (g == OTHER and (f.type == "TE").any())]
    h.append(Line2D([], [], color=_gcol(NEW_G), ls=(0, (3, 2)), lw=0.8, label="new insertion site"))
    fig.legend(handles=h, loc="lower center", ncol=len(h), frameon=False, fontsize=FS_XS - 1,
               bbox_to_anchor=(0.56, -0.005), columnspacing=0.9, handlelength=1.2, handletextpad=0.3)
    rule = f.rule.iloc[0] if "rule" in f.columns else ""
    fig.text(L_, 0.995, f"IPO323 WT, parent vs SC2; log2(ChIP / input) (genome z), "
             f"{int(t.end.iloc[0] - t.start.iloc[0])}-bp bins; locus: CHIP_07 rule ({rule})",
             fontsize=FS_XS - 0.5, va="top", color="#555555")


def panel_d_profiles(fig):
    """lines 1-3: profiles of the TE groups in the four lines (own assemblies) = Supp Fig 13a layout."""
    plot_four_line_profiles(fig, _psrc("prof13"), os.path.join(IN, "IPO323_lines_genome_norm.tsv"), D_SHOW_ALL)


def panel_c(fig):
    """lines 1 + 2: profiles (own assemblies) of WT parent and WT SC2; rows = marks, columns = TE groups."""
    if not os.path.exists(_psrc("prof13")):
        return
    d = pd.read_csv(_psrc("prof13"), sep="\t")
    d["xp"] = np.where(d.region == "up", (d.x + 2000) / 2000, np.where(d.region == "body", 1 + d.x, 2 + d.x / 2000))
    lcol = {ln: c for ln, _, c, _ in C_LINES}
    lls = {ln: ls for ln, _, _, ls in C_LINES}
    rts = ((("all", 0.3, 0.0, 0.5),) if C_SHOW_ALL else ()) + (("unique", 1.0, 0.15, 0.8),)
    for r_, m in enumerate(MARKS):
        axes, lims = [], []
        for c_, (g, lab) in enumerate(C_GROUPS_P):
            ax = fig.add_axes([0.1 + c_ * 0.178, 0.70 - r_ * 0.235, 0.16, 0.2])
            for ln, _, _, _ in C_LINES:
                for rt, al, af, lw in rts:
                    x = d[(d.line == ln) & (d.group == g) & (d.mark == m) & (d.read_type == rt)].sort_values("xp")
                    if not len(x):
                        continue
                    y = x["mean"].where(x.n >= PROFILE_MIN_N)
                    e = x.se.where(x.n >= PROFILE_MIN_N)
                    if af:
                        ax.fill_between(x.xp, y - e, y + e, color=lcol[ln], alpha=af, lw=0)
                    ax.plot(x.xp, y, color=lcol[ln], ls=lls[ln], lw=lw, alpha=al)
                    lims += list((y - e.fillna(0)).dropna()) + list((y + e.fillna(0)).dropna())
            for v in (1, 2):
                ax.axvline(v, color="grey", lw=0.3, ls=":")
            ax.axhline(0, color="grey", lw=0.3)
            ax.set_xlim(0, 3)
            ax.set_xticks([0, 1, 2, 3], ["−2", "start", "end", "+2"] if r_ == len(MARKS) - 1 else [],
                          fontsize=FS_XS - 0.5)
            ax.tick_params(labelsize=FS_XS - 0.5, length=2)
            if r_ == 0:
                ax.set_title(lab, fontsize=FS_XS, pad=2, color=_gcol(g))
            if c_ == 0:
                ax.set_ylabel(m, fontsize=FS_XS)
            else:
                ax.tick_params(labelleft=False)
            _clean(ax)
            axes.append(ax)
        if lims:                                               # shared per mark, 0 in the centre
            L = max(abs(v) for v in lims) * 1.06
            for ax in axes:
                ax.set_ylim(-L, L)
    fig.text(0.015, 0.5, "log2(ChIP / input) (genome z)", rotation=90, ha="left", va="center", fontsize=FS_XS)
    h = [Line2D([], [], color=lcol[ln], ls=lls[ln], lw=1.0, label=lab) for ln, lab, _, _ in C_LINES] + \
        ([Line2D([], [], color="black", lw=0.6, alpha=0.3, label="all reads (incl. multimapping)")] if C_SHOW_ALL else [])
    fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.55, 0.0),
               columnspacing=1.2, handlelength=1.8)
    fig.text(0.11, 0.985, "own assemblies; kb from the copy (body scaled); mean ± SE over copies (unique reads; "
             "all reads translucent); new insertions: WT SC2 only", fontsize=FS_XS - 0.5, va="top", color="#555555")


def panel_d(fig):
    """line 1: body and 0.25-2.5 kb flank levels within WT SC2, vs the matched other TEs (Mann-Whitney, BH)."""
    if not os.path.exists(_psrc("l1")):
        return
    d = pd.read_csv(_psrc("l1"), sep="\t")
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        for j, reg in enumerate(("body", "flank")):
            ax = fig.add_axes([AX_L + k * AX_STEP + j * (AX_W / 2 + 0.005), 0.12, AX_W / 2 - 0.005, 0.66])
            ref = d[(d.region == reg) & (d.mark == m) & (d.group == OTHER)]
            if len(ref):
                ax.axvline(ref["median"].iloc[0], color=_gcol(OTHER), lw=0.5, ls=":")
            for i, (g, _) in enumerate(D_GROUPS):
                r = d[(d.region == reg) & (d.mark == m) & (d.group == g)]
                if not len(r):
                    continue
                r = r.iloc[0]
                y = len(D_GROUPS) - 1 - i
                ax.plot([r.ci95_low, r.ci95_high], [y, y], color=_gcol(g), lw=0.8)
                ax.scatter(r["median"], y, s=9, color=_gcol(g), edgecolor="black", lw=0.3, zorder=3)
                st = _stars(r.get("P_BH", np.nan))
                if st:
                    ax.text(1.0, y, st, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=FS_XS - 1,
                            color=_gcol(g))
                lims += [r.ci95_low, r.ci95_high]
            ax.axvline(0, color="grey", lw=0.4)
            ax.set_ylim(-0.6, len(D_GROUPS) - 0.4)
            ax.set_yticks(range(len(D_GROUPS))[::-1], [l for _, l in D_GROUPS] if (k == 0 and j == 0) else [],
                          fontsize=FS_XS)
            for (g, _), t in zip(D_GROUPS, ax.get_yticklabels()):
                t.set_color(_gcol(g))
            ax.tick_params(labelsize=FS_XS - 0.5)
            ax.set_title(f"{m}\n{'TE body' if reg == 'body' else 'flank 0.25–2.5 kb'}" if j == 0 else
                         "\nflank 0.25–2.5 kb", fontsize=FS_XS, pad=2)
            _clean(ax)
            axes.append(ax)
    if lims:
        L = max(abs(v) for v in lims if np.isfinite(v)) * 1.08
        for ax in axes:
            ax.set_xlim(-L, L)
    fig.text(0.5, 0.01, "log2(ChIP / input) (genome z), median ± bootstrap 95 % CI", ha="center", fontsize=FS_XS)
    fig.text(AX_L, 0.985, "within WT 18C R3 SC2 (own assembly); dotted: matched-TE median; stars: vs matched TEs "
             "(Mann–Whitney, BH)", fontsize=FS_XS, va="top", color="#555555")


def panel_e(fig):
    """lines 2 + 3: change after evolution (evolved - parent, WT parent assembly) vs distance from the junction, plus
    the TE body (left); WT (top) and +dim2 (bottom; the WT insertion sites, empty in +dim2)."""
    if not os.path.exists(_psrc(E_SRC)):
        fig.text(0.5, 0.5, f"{PAGE_FILES[E_SRC][1]} not found (CHIP_04)", ha="center", fontsize=FS_S, color="grey")
        return
    from matplotlib.legend_handler import HandlerTuple
    d = pd.read_csv(_psrc(E_SRC), sep="\t")
    if "region" not in d.columns:
        d["region"] = "flank"
    off = np.linspace(-0.09, 0.09, len(E_GROUPS_FL))
    axes, lims = [], []
    nr = len(E_GENOTYPES)
    G_ = E_GEOM[E_LAYOUT]
    E_L, E_STEP, E_W = G_["L"], G_["STEP"], G_["W"]
    hh = G_["hh"] if nr == 2 else 0.6
    for r_, gt in enumerate(E_GENOTYPES):
        dd = d[d.genotype == gt]
        last = r_ == nr - 1
        for k, m in enumerate(MARKS):
            ax = fig.add_axes([E_L + k * E_STEP, G_["rows"][r_] if nr == 2 else 0.2, E_W, hh])
            for (g, _), o in zip(E_GROUPS_FL, off):
                x = dd[(dd.mark == m) & (dd.group == g) & (dd.region == "flank")].sort_values("distance")
                if g == RANDOM_G:
                    ax.fill_between(x.distance / 1000, x["mean"] - x.se, x["mean"] + x.se, color=_gcol(g), alpha=0.3,
                                    lw=0, zorder=1)
                    ax.plot(x.distance / 1000, x["mean"], ls=":", lw=1.0, color="#555555", zorder=2)
                    continue
                if g == OTHER:
                    ax.fill_between(x.distance / 1000, x["mean"] - x.se, x["mean"] + x.se, color=_gcol(g), alpha=0.18,
                                    lw=0, zorder=1)
                    ax.plot(x.distance / 1000, x["mean"], ls="--", lw=0.8, color=_gcol(g), zorder=2)
                    b_ = dd[(dd.mark == m) & (dd.group == g) & (dd.region == "body")]
                    if len(b_):
                        bx, by = E_BODY_X + o * 2, b_["mean"].iloc[0]
                        ax.errorbar(bx, by, yerr=b_.se.iloc[0], fmt="s", ms=2.5, mfc="white", elinewidth=0.5,
                                    capsize=0, color=_gcol(g), zorder=3)
                        if len(x):
                            ax.plot([bx, x.distance.iloc[0] / 1000], [by, x["mean"].iloc[0]], color=_gcol(g), lw=0.6,
                                    ls="--")
                        lims += [by - b_.se.iloc[0], by + b_.se.iloc[0]]
                    lims += list((x["mean"] - x.se).dropna()) + list((x["mean"] + x.se).dropna())
                    continue
                mfc = _gcol(g) if not (g == NEW_G and gt == "+dim2") else "white"
                ax.errorbar(x.distance / 1000 + o, x["mean"], yerr=x.se, fmt="o-", ms=2, lw=0.6, elinewidth=0.5,
                            capsize=0, color=_gcol(g), mfc=mfc, zorder=3 if g == NEW_G else 2)
                lims += list((x["mean"] - x.se).dropna()) + list((x["mean"] + x.se).dropna())
                b_ = dd[(dd.mark == m) & (dd.group == g) & (dd.region == "body")]
                if len(b_):
                    bx, by = E_BODY_X + o * 2, b_["mean"].iloc[0]
                    ax.errorbar(bx, by, yerr=b_.se.iloc[0], fmt="s", ms=2.5, elinewidth=0.5, capsize=0,
                                color=_gcol(g), zorder=3)
                    if len(x):
                        ax.plot([bx, x.distance.iloc[0] / 1000 + o], [by, x["mean"].iloc[0]], color=_gcol(g), lw=0.6)
                    lims += [by - b_.se.iloc[0], by + b_.se.iloc[0]]
            ax.axvline(-0.1, color="grey", lw=0.4, ls="--")
            ax.axhline(0, color="grey", lw=0.4)
            ax.set_xlim(E_BODY_X - 0.4, 5.2)
            ax.set_xticks([E_BODY_X, 0.25, 1, 2, 3, 4, 5], ["TE body", "0.25", "1", "2", "3", "4", "5"]
                          if last else [], fontsize=FS_XS)
            ax.tick_params(labelsize=FS_XS)
            if r_ == 0:
                ax.set_title(m, fontsize=FS_S, pad=3)
            if last:
                ax.set_xlabel("distance from junction (kb)", fontsize=FS_XS, labelpad=1)
            if k == 0:
                ax.set_ylabel(f"{gt}\nΔ log2(ChIP / input)\n(evolved − parent)" if E_SRC == "win_gm" else
                              f"{gt}\nΔ genome z\n(evolved − parent)", fontsize=FS_XS)
            else:
                ax.tick_params(labelleft=False)
            _clean(ax)
            axes.append(ax)
    if lims:
        L = max(abs(v) for v in lims if np.isfinite(v)) * 1.08
        for ax in axes:
            ax.set_ylim(-L, L)
    n = d[(d.genotype == "WT") & (d.window == 0) & (d.mark == MARKS[0])].set_index("group").n
    h = []
    for g, lab in E_GROUPS_FL:
        lab = f"{lab} (n = {int(n.get(g, 0))})"
        if g == RANDOM_G:
            h.append(((Line2D([], [], color="#555555", ls=":", lw=1.0), Patch(facecolor=_gcol(g), alpha=0.3, lw=0)),
                      lab))
        elif g == OTHER:
            h.append(((Line2D([], [], color=_gcol(g), ls="--", lw=0.8), Patch(facecolor=_gcol(g), alpha=0.18, lw=0)),
                      lab))
        else:
            h.append((Line2D([], [], color=_gcol(g), marker="o", ms=3, lw=0.8), lab))
    if "+dim2" in E_GENOTYPES:
        h.append((Line2D([], [], color=_gcol(NEW_G), marker="o", ms=3, mfc="white", lw=0.8),
                  "+dim2: WT insertion sites (empty)"))
    h.append((Line2D([], [], color="#555555", marker="s", ms=3, ls=""), "TE body (old copies)"))
    lkw = (dict(loc="center left", ncol=1, bbox_to_anchor=(E_L + 2 * E_STEP + E_W + 0.02, 0.5), labelspacing=0.6)
           if E_LAYOUT == "side" else dict(loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.01), columnspacing=0.8))
    fig.legend([x for x, _ in h], [l for _, l in h], frameon=False, fontsize=FS_XS - 0.5, handlelength=1.6, **lkw,
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0)})
    fig.text(E_L, 0.985, "WT SC2 on its own assembly, other lines on the WT parent assembly; " +
             ("log2(ChIP / input) − genome-wide mean" if E_SRC == "win_gm" else
             "log2(ChIP / input), genome z") + "; mean ± SE per 500-bp window", fontsize=FS_XS, va="top",
             color="#555555")


def _side_axes(fig):
    ax = fig.add_axes([0.42, 0.3, 0.52, 0.55])
    ax.set_ylim(-0.6, len(SIDE_GROUPS) - 0.4)
    ax.set_yticks(range(len(SIDE_GROUPS))[::-1], [l for _, l in SIDE_GROUPS], fontsize=FS_XS - 0.5)
    for (g, _), t in zip(SIDE_GROUPS, ax.get_yticklabels()):
        t.set_color(_gcol(g))
    ax.tick_params(labelsize=FS_XS - 0.5)
    _clean(ax)
    return ax


def _hl_ci(a, b, alpha=0.05):
    """Hodges-Lehmann shift of a vs b (median of all pairwise differences a_i - b_j) with its distribution-free
    (Moses) 95 % CI: the k-th and (mn+1-k)-th ordered pairwise difference, k from the normal approximation of the
    rank-sum statistic. This is the interval that corresponds to the Mann-Whitney test of the same two samples, so
    the bar, its CI and the star are one inference. The CI is NOT adjusted for multiple testing; the printed P is."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    m, n = len(a), len(b)
    if not m or not n:
        return np.nan, np.nan, np.nan
    d = np.sort(np.subtract.outer(a, b).ravel())
    mn = m * n
    from scipy import stats
    z = stats.norm.ppf(1 - alpha / 2)
    k = max(int(np.ceil(mn / 2 - z * np.sqrt(mn * (m + n + 1) / 12))), 1)
    return float(np.median(d)), float(d[k - 1]), float(d[mn - k])


def panel_side_hl(fig):
    """e on the page: Hodges-Lehmann shift of each group's SIDE_MARK change in the SIDE_FLANK flank against the
    matched other TEs, in WT and +dim2 (0 = the group changes like the matched TEs), with the distribution-free
    (Moses) 95 % CI of each bar. The reported test is the WT - +dim2 contrast only (per site, the WT change minus
    the change at the same position in +dim2, group vs matched TEs): its exact BH P value is printed in the column
    on the right. The per-genotype bars are shown as the effect sizes the contrast is built from and are not
    tested separately."""
    if not os.path.exists(_psrc("rob")):
        fig.text(0.5, 0.5, "IPO323_flank_robust.tsv not found\n(run CHIP_04)", ha="center", fontsize=FS_XS,
                 color="grey")
        return
    d = pd.read_csv(_psrc("rob"), sep="\t")
    d = d[(d.mark == SIDE_MARK) & (d.flank == SIDE_FLANK)]
    ci = {}
    if os.path.exists(_psrc("sites_fl")):                 # per-site values -> CI of each HL
        s = pd.read_csv(_psrc("sites_fl"), sep="\t")
        for gt, (par, ev) in (("WT", ("IPO323_WT_parent", "IPO323_WT_18C_R3_SC2")),
                              ("+dim2", ("IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1"))):
            cp, ce = f"{SIDE_MARK}_{par}_{SIDE_FLANK}", f"{SIDE_MARK}_{ev}_{SIDE_FLANK}"
            if cp not in s.columns or ce not in s.columns:
                continue
            ch = (s[ce] - s[cp]).to_numpy(float)
            ref = ch[(s.group == OTHER).to_numpy()]
            for g, _ in SIDE_GROUPS:
                ci[(g, gt)] = _hl_ci(ch[(s.group == g).to_numpy()], ref)
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    ax = _side_axes(fig)
    bh_ = 0.36
    for i, (g, _) in enumerate(SIDE_GROUPS):
        r = d[d.group == g]
        if not len(r):
            continue
        r = r.iloc[0]
        y = len(SIDE_GROUPS) - 1 - i
        for gt, o in (("WT", bh_ / 2), ("+dim2", -bh_ / 2)):
            v = r.get(f"HL_{gt}", np.nan)
            if not np.isfinite(v):
                continue
            ax.barh(y + o, v, bh_ * 0.95, color=gcol[gt], lw=0)
            c_ = ci.get((g, gt))
            if c_ and np.isfinite(c_[1]):
                ax.plot([c_[1], c_[2]], [y + o] * 2, color="black", lw=0.5, solid_capstyle="butt", zorder=3)
        ax.text(1.03, y, _pstr(r.get("P_MWU_D" + ("" if SIDE_P == "raw" else "_BH"), np.nan)),
                transform=ax.get_yaxis_transform(), ha="left",
                va="center", fontsize=FS_XS - 1)          # exact P of the WT - +dim2 contrast
    ax.axvline(0, color="black", lw=0.5, ls="--")
    ax.set_xlabel("H–L shift vs matched TEs\n(genome z)", fontsize=FS_XS - 0.5, labelpad=1)
    ax.set_title(f"{SIDE_MARK}, flank {SIDE_FLANK.replace('-', '–')}", fontsize=FS_XS, pad=3)
    ax.text(1.03, len(SIDE_GROUPS) - 0.45, "P, WT vs\n+dim2", transform=ax.get_yaxis_transform(), ha="left",
            va="bottom", fontsize=FS_XS - 1, color="#555555", linespacing=0.9)
    h = [Patch(facecolor=gcol[gt], label=gt) for gt in ("WT", "+dim2")] + \
        [Line2D([], [], color="black", lw=0.5, label="95 % CI")]
    fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=FS_XS - 1, bbox_to_anchor=(0.6, -0.01),
               handlelength=1.0, columnspacing=0.6)


def panel_side_int(fig):
    """line 3: WT - +dim2 interaction (group x genotype; one ANCOVA over both genotypes, ref. matched TEs) for
    SIDE_MARK in the SIDE_FLANK flank, +- 95 % CI, BH stars."""
    if not os.path.exists(_psrc("int")):
        fig.text(0.5, 0.5, "IPO323_flank_interaction.tsv not found", ha="center", fontsize=FS_XS, color="grey")
        return
    d = pd.read_csv(_psrc("int"), sep="\t")
    d = d[(d.mark == SIDE_MARK) & (d.flank == SIDE_FLANK)]
    ax = _side_axes(fig)
    lims = []
    for i, (g, _) in enumerate(SIDE_GROUPS):
        r = d[d.group == g]
        if not len(r):
            continue
        r = r.iloc[0]
        y = len(SIDE_GROUPS) - 1 - i
        ax.plot([r.ci_lo, r.ci_hi], [y, y], color=_gcol(g), lw=0.9)
        ax.scatter(r.interaction_WT_minus_dim2, y, s=14, color=_gcol(g), edgecolor="black", lw=0.3, zorder=3)
        ax.text(1.02, y, _stars(r.P_BH) or "n.s.", transform=ax.get_yaxis_transform(), ha="left", va="center",
                fontsize=FS_XS - 1)
        lims += [r.ci_lo, r.ci_hi]
    ax.axvline(0, color="grey", lw=0.5)
    if lims:
        L = max(abs(v) for v in lims if np.isfinite(v)) * 1.1
        ax.set_xlim(-L, L)
    ax.set_xlabel("WT − +dim2 change\n(ANCOVA, vs matched TEs)", fontsize=FS_XS - 0.5, labelpad=1)
    ax.set_title(f"{SIDE_MARK}, flank {SIDE_FLANK.replace('-', '–')}", fontsize=FS_XS, pad=3)


def panel_side_frac(fig):
    """% of sites whose SIDE_MARK change (SIDE_FLANK flank, genome z) is above the 75th percentile of the matched TEs'
    change (25 % expected), WT (blue) vs +dim2 (yellow). After each bar: P of that group vs the matched TEs within
    that genotype. Column on the right: P of the per-site WT - +dim2 change vs the matched TEs. SIDE_P picks raw
    or BH-adjusted values for both."""
    if not os.path.exists(_psrc("rob")):
        fig.text(0.5, 0.5, "IPO323_flank_robust.tsv not found\n(run CHIP_04)", ha="center", fontsize=FS_XS,
                 color="grey")
        return
    d = pd.read_csv(_psrc("rob"), sep="\t")
    d = d[(d.mark == SIDE_MARK) & (d.flank == SIDE_FLANK)]
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    ax = _side_axes(fig)
    bx = ax.get_position()
    ax.set_position([bx.x0, bx.y0, bx.width * 0.80, bx.height])     # room for the P column on the right
    bh_ = 0.36
    for i, (g, _) in enumerate(SIDE_GROUPS):
        r = d[d.group == g]
        if not len(r):
            continue
        r = r.iloc[0]
        y = len(SIDE_GROUPS) - 1 - i
        for gt, o in (("WT", bh_ / 2), ("+dim2", -bh_ / 2)):
            v = 100 * r[f"frac_above_refQ75_{gt}"]
            ax.barh(y + o, v, bh_ * 0.95, color=gcol[gt], lw=0)
            pv = r.get(f"P_MWU_{gt}" + ("" if SIDE_P == "raw" else "_BH"), np.nan)   # bar vs matched TEs
            if np.isfinite(pv) and g != "other TEs":
                ax.text(v + 1.2, y + o, _pstr(pv), ha="left", va="center", fontsize=FS_XS - 1.5,
                        color=gcol[gt])
        ax.text(1.03, y, _pstr(r.get("P_MWU_D" + ("" if SIDE_P == "raw" else "_BH"), np.nan)),
                transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=FS_XS - 1)      # exact P of the WT - +dim2 contrast
    ax.axvline(25, color="black", lw=0.5, ls="--")
    ax.set_xlim(0, max(78, ax.get_xlim()[1]))          # room for the per-bar P at the end of each bar
    ax.set_xlabel("% of sites above the\nmatched-TE 75th pct", fontsize=FS_XS - 0.5, labelpad=1)
    ax.set_title(f"{SIDE_MARK}, flank {SIDE_FLANK.replace('-', '–')}", fontsize=FS_XS, pad=3)
    ax.text(1.03, len(SIDE_GROUPS) - 0.45, "P, WT vs\n+dim2", transform=ax.get_yaxis_transform(), ha="left",
            va="bottom", fontsize=FS_XS - 1, color="#555555", linespacing=0.9)
    h = [Patch(facecolor=gcol[gt], label=gt) for gt in ("WT", "+dim2")] + \
        [Line2D([], [], color="black", ls="--", lw=0.5, label="expected")]
    fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=FS_XS - 1, bbox_to_anchor=(0.6, -0.01),
               handlelength=1.0, columnspacing=0.6)


def panel_side(fig):
    {"int": panel_side_int, "frac": panel_side_frac, "hl": panel_side_hl}[D_SIDE](fig)






PAGE_PANELS = {"a": (panel_a, (W_AB, PAGE_ROW_H["abc"] / 2)), "b": (panel_b, (W_AB, PAGE_ROW_H["abc"] / 2)),
               "c": (panel_c, (PAGE_W - W_AB, PAGE_ROW_H["abc"])), "d": (panel_e, (PAGE_W - W_SIDE, PAGE_ROW_H["d"])),
               "e": (panel_side, (W_SIDE, PAGE_ROW_H["d"]))}

# earlier trial panels (WT SC2 only), saved as extras
EXTRA = {"_extra_body": (panel_e_bar, (PAGE_W, E_H)), "_extra_sc2profile": (panel_f_sc2, (PAGE_W, F_H)),
         "_extra_d_change": (panel_d_change, (PAGE_W, 52)), "_extra_SC2_levels": (panel_d, (PAGE_W, 52)),
         "_extra_locus": (panel_c_locus, (PAGE_W - W_AB, 84)),
         "_extra_profiles_S13layout": (panel_d_profiles, (PAGE_W, 92)),
         "_extra_e_int": (panel_side_int, (W_SIDE, 80)), "_extra_e_frac": (panel_side_frac, (W_SIDE, 80))}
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
    fig = plt.figure(figsize=(PAGE_W * MM, sum(PAGE_ROW_H.values()) * MM))
    rows = fig.subfigures(2, 1, height_ratios=[PAGE_ROW_H[r] for r in ("abc", "d")], hspace=0.0)
    top = rows[0].subfigures(1, 2, width_ratios=[W_AB, PAGE_W - W_AB], wspace=0.0)
    ab = top[0].subfigures(2, 1, hspace=0.0)
    bot = rows[1].subfigures(1, 2, width_ratios=[PAGE_W - W_SIDE, W_SIDE], wspace=0.0)
    for sfig, lab in ((ab[0], "a"), (ab[1], "b"), (top[1], "c"), (bot[0], "d"), (bot[1], "e")):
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
    if os.path.isdir(LOCAL_OUT):
        build_source()
    build_page_source()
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