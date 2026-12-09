#!/usr/bin/env python3
"""Supplementary Figure 8 — chromatin change in the flanks of new and old passenger copies after evolution

All four lines on the IPO323 WT parent assembly (2wtParent); log2(ChIP / input) minus the genome-wide mean of that line
and mark; bp without unique input coverage left out (CHIP_04).
  NEW LAYOUT (trial): a = per-site change (0.25-2.5 kb flank, genome z), WT and +dim2, rank-based tests (CHIP_04
  IPO323_flank_robust.tsv); b = ANCOVA vs random TE junctions (below); c = ANCOVA vs matched TE edges + WT x +dim2
  interaction (Fig 3 module, panel_f); d = +dim2 peak coverage (old c, below); e = flank windows in genome z (Fig 3d
  with E_SRC = "win"). Extras: WTwindows (old a), dim2.
  old a  WT: mean delta log2(ChIP / input) (WT 18C R3 SC2 - WT parent) +- SE per 500-bp window vs distance from the junction
     (0.25-5 kb, both flanks pooled): new insertions (empty site in the parent), old passengers (not expressed /
     expressed, 5mC gain / expressed, no gain; copy edges) and random TE junctions (shaded band + dotted line)
  b  ANCOVA per mark and genotype: after ~ before + group (reference = random TE junctions): group coefficient
     (adjusted difference in flank log2 ratio from random TE junctions) +- 95 % CI, flank 0.25-5 kb; WT (blue) and
     +dim2 (yellow) in the same axes; new insertions in WT only
  c  +dim2: flank peak coverage (% of the 0.25-5 kb flank bp in consensus peaks) in the +dim2 parent (light) and
     +dim2 18C R2 SC1 (dark), mean +- SE per group; BH P of the paired Wilcoxon (top) and of the change vs random TE
     junctions (Mann-Whitney, bottom); title: genome-wide consensus-peak Mb parent -> evolved
Steps:
  1. source data : FINAL/local/out/CHIP/IPO323_flank_* -> figures/source_data_renumbered/SuppFig8/SuppFig8_*.tsv
  2. plots       : panels -> figures/output_renumbered/SuppFig8<panel>.pdf/.png and the page -> SuppFig8.pdf/.png
Extra (not in the page): SuppFig8dim2 = panel a for +dim2 (+dim2 18C R2 SC1 - +dim2 parent, parental copies only)
Usage:  python SuppFig8.py  |  python SuppFig8.py --panel a  |  python SuppFig8.py --source-only
Upstream: CHIP_01_kmer_mappability.py, RNA_03_TPM_IPO323.py, CHIP_04_flanks.py.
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
from matplotlib.patches import Patch
from matplotlib.legend_handler import HandlerTuple
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style
import SuppFig8 as S7                     # shared rcParams and helpers

FIG = "SuppFig9"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "CHIP")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", FIG)
OUT = os.path.join(FIGDIR, "output_renumbered")

FS_M, FS_S, FS_XS, FS_PANEL = S7.FS_M, S7.FS_S, S7.FS_XS, S7.FS_PANEL
MM = S7.MM
PAGE_W = 183
ROW_H = {"a": 46, "b": 100}             # body ANCOVA moved to Supp Fig 7d            # page 230 mm (old a = per-site panel removed)
B_ERR = "ci95"               # b: error bar = "se" (± 1 SE) or "ci95" (95 % CI); stars always from the model P
W_B = 76
MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
NEW, RANDOM = "new insertion", "random TE junction"
OLD = [("passenger: not expressed", "old: not expressed"),
       ("passenger: expressed, 5mC gain", "old: expressed, 5mC gain"),
       ("passenger: expressed, no 5mC gain", "old: expressed, no gain")]
A_GROUPS = [(NEW, "new insertions")] + OLD + [(RANDOM, "random TE junctions")]
B_GROUPS = OLD + [(RANDOM, "random TE junctions")]
GROUP_COL = dict(S7.GROUP_COL, **{NEW: style.sig(14), RANDOM: "#9a9a9a"})
LINES = [("IPO323_WT_parent", "WT parent"), ("IPO323_WT_18C_R3_SC2", "WT 18C R3 SC2"),
         ("IPO323_dim2_parent", "+dim2 parent"), ("IPO323_dim2_18C_R2_SC1", "+dim2 18C R2 SC1")]
LINE_COL = {l: (style.COL_MINUS if "_WT_" in l else style.COL_PLUS) for l, _ in LINES}
A_GENOTYPE = "WT"
B_GENOTYPE = "+dim2"
D_FLANK = "5kb"
DELTA = "Δ log2(ChIP / input)\n(evolved − parent)"

FILES = {"win": "SuppFig8_windows.tsv", "peak": "SuppFig8d_peak_change.tsv", "anc": "SuppFig8b_ancova.tsv",
         "genes": "SuppFig8d_genes_near_insertions.tsv", "gtests": "SuppFig8d_genes_tests.tsv",
         "banc": "SuppFig8b_body_ancova.tsv", "bint": "SuppFig8b_body_interaction.tsv",
         "sites": "SuppFig8a_sites.tsv", "robust": "SuppFig8a_robust.tsv", "slopes": "SuppTable_flank_slopes.tsv",
         "fint": "SuppFig9a_flank_interaction.tsv"}
UPSTREAM = {"win": "IPO323_flank_windows.tsv", "peak": "IPO323_flank_peak_change.tsv",
            "genes": "IPO323_genes_near_insertions.tsv", "gtests": "IPO323_genes_near_insertions_tests.tsv",
            "anc": "IPO323_flank_ancova.tsv", "banc": "IPO323_body_ancova.tsv", "bint": "IPO323_body_interaction.tsv", "sites": "IPO323_flank_sites.tsv", "robust": "IPO323_flank_robust.tsv",
            "slopes": "IPO323_flank_slopes.tsv",
            "fint": "IPO323_flank_interaction.tsv"}
SITE_FLANK = "0.25-2.5kb"      # a: per-site change in this flank set (genome z, as the ANCOVA)
SITE_GROUPS = [(NEW, "new\ninsertions"), ("passenger: expressed, no 5mC gain", "expr.,\nno gain"),
               ("passenger: expressed, 5mC gain", "expr.,\n5mC gain"), ("passenger: not expressed", "not\nexpressed"),
               ("other TEs", "matched\nTEs")]
SITE_CLIP = (0.02, 0.98)       # a: y range = these quantiles of all values (outliers beyond are drawn at the edge)


def _stars(p):
    return "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."


def src(k):
    return os.path.join(SRC, FILES[k])


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in UPSTREAM.items():
        p = os.path.join(IN, f)
        if os.path.exists(p):
            pd.read_csv(p, sep="\t").to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run CHIP_04)")
    print(f"Source data -> {SRC}")


def _ok(fig, k):
    if not os.path.exists(src(k)):
        fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")
        return False
    return True


def _delta_panel(fig, genotype, groups, title):
    if not _ok(fig, "win"):
        return
    d = pd.read_csv(src("win"), sep="\t")
    d = d[d.genotype == genotype]
    off = np.linspace(-90, 90, len(groups))
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.315, 0.3, 0.25, 0.56])
        for (g, _), o in zip(groups, off):
            x = d[(d.mark == m) & (d.group == g)].sort_values("distance")
            if g == RANDOM:
                ax.fill_between(x.distance / 1000, x["mean"] - x.se, x["mean"] + x.se, color=GROUP_COL[g], alpha=0.3,
                                lw=0, zorder=1)
                ax.plot(x.distance / 1000, x["mean"], ls=":", lw=1.0, color="#555555", zorder=2)
                continue
            ax.errorbar(x.distance / 1000 + o / 1000, x["mean"], yerr=x.se, fmt="o-", ms=2, lw=0.6, elinewidth=0.5,
                        capsize=0, color=GROUP_COL[g], zorder=3 if g == NEW else 2)
        ax.axhline(0, color="grey", lw=0.4)
        ax.set_xlim(0, 5.2)
        ax.set_xticks([0.25, 1, 2, 3, 4, 5], ["0.25", "1", "2", "3", "4", "5"], fontsize=FS_XS)
        ax.set_xlabel("distance from junction (kb)", fontsize=FS_S, labelpad=1)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=3)
        if k == 0:
            ax.set_ylabel(DELTA, fontsize=FS_S)
        S7._clean(ax)
    n = d[(d.window == 0) & (d.mark == MARKS[0])].set_index("group").n
    h = []
    for g, lab in groups:
        lab = f"{lab} (n = {int(n.get(g, 0))})"
        if g == RANDOM:
            h.append((Line2D([], [], color="#555555", ls=":", lw=1.0), Patch(facecolor=GROUP_COL[g], alpha=0.3, lw=0)))
            h[-1] = (h[-1], lab)
        else:
            h.append((Line2D([], [], color=GROUP_COL[g], marker="o", ms=3, lw=0.8), lab))
    fig.legend([x for x, _ in h], [l for _, l in h], loc="lower center", ncol=5, frameon=False, fontsize=FS_XS,
               bbox_to_anchor=(0.5, 0.0), columnspacing=1.0, handlelength=1.6,
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0)})
    fig.text(0.99, 0.97, title, ha="right", va="top", fontsize=FS_XS, color="#555555")


def panel_a(fig):
    _delta_panel(fig, "WT", A_GROUPS, "WT 18C R3 SC2 − WT parent; mean ± SE per 500-bp window")


def _pfmt(p):
    return S7._pnum(p)            # shared format with Supp Fig 8b


D_GROUPS = [(NEW, "new insertions"), ("passenger: expressed, no 5mC gain", "expr., no gain"),
            ("passenger: expressed, 5mC gain", "expr., 5mC gain"), ("passenger: not expressed", "not expressed"),
            ("other TEs", "matched TEs")]
D_YMAX = 100                 # d: fixed y axis 0 - D_YMAX % (as Supp Fig 7b); None = shared per mark
D_READS = "all"              # d: peak sets from "all" reads (incl. multimappers) or "unique" reads (CHIP_04)
D_REF = "matched"            # d: second P = change vs "matched" TEs or vs "random" TE junctions (Mann-Whitney, BH)


def panel_c(fig):
    """flank peak coverage (% of the 0.25-5 kb flank bp in consensus peaks) in the parent (light) and the evolved line
    (dark) per group, mean +- SE; rows = WT (top) and +dim2 (bottom); above the bars: BH P of the paired Wilcoxon
    (evolved vs parent) and of the change vs matched TEs (or random junctions, D_REF; Mann-Whitney)."""
    if not _ok(fig, "peak"):
        return
    d0 = pd.read_csv(src("peak"), sep="\t")
    if "reads" in d0.columns:
        d0 = d0[d0.reads == D_READS]
    col_of = {**GROUP_COL, "other TEs": "#4d4d4d"}
    refcol = "P_change_vs_matched_MWU_BH" if D_REF == "matched" else "P_change_vs_random_MWU_BH"
    bw = 0.36
    ax_m, top_m = {m: [] for m in MARKS}, {m: 0 for m in MARKS}     # y shared per mark (WT and +dim2 rows)
    for r_, gt in enumerate(("WT", "+dim2")):
        d = d0[d0.genotype == gt]
        groups = [(g, l) for g, l in D_GROUPS if not (g == NEW and gt == "+dim2")]
        for k, m in enumerate(MARKS):
            colw = (S7.AX4_W - 2 * 0.045) / 3        # same x geometry as Supp Fig 8
            ax = fig.add_axes([S7.AX4_L + k * (colw + 0.045), 0.64 - r_ * 0.50, colw, 0.23])
            top = 0
            for i, (g, _) in enumerate(groups):
                r = d[(d.mark == m) & (d.group == g)]
                if not len(r):
                    continue
                r = r.iloc[0]
                for j, (col, sec, alpha) in enumerate((("parent_pct", "parent_se", 0.4),
                                                       ("evolved_pct", "evolved_se", 1.0))):
                    x = i + (j - 0.5) * bw
                    ax.bar(x, r[col], width=bw * 0.95, color=col_of.get(g, "#777777"), alpha=alpha, lw=0)
                    ax.errorbar(x, r[col], yerr=r[sec], color="black", lw=0.5, capsize=0)
                    top = max(top, r[col] + (r[sec] if np.isfinite(r[sec]) else 0))
                lab = _pfmt(r.get("P_paired_wilcoxon_BH", np.nan))
                if g not in ("other TEs", RANDOM) or (D_REF == "random" and g == "other TEs"):
                    lab += f"\n{_pfmt(r.get(refcol, np.nan))}"
                ax.text(i, 1.01, lab, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                        fontsize=FS_XS - 0.5, linespacing=0.9)
            ax_m[m].append(ax)
            top_m[m] = max(top_m[m], top)
            ax.set_xticks(range(len(groups)), [l for _, l in groups] if r_ == 1 or gt == "WT" else [],
                          rotation=30, ha="right", fontsize=FS_XS - 0.5)
            for (g, _), t in zip(groups, ax.get_xticklabels()):
                t.set_color(col_of.get(g, "black"))
            ax.set_xlim(-0.6, len(groups) - 0.4)
            ax.tick_params(labelsize=FS_XS)
            q = d[d.mark == m]
            mb = (f"{q.parent_peaks_Mb.iloc[0]:.1f} → {q.evolved_peaks_Mb.iloc[0]:.1f} Mb"
                  if len(q) and "parent_peaks_Mb" in q.columns else "")
            ax.set_title(f"{gt} {m}  ({mb})", fontsize=FS_XS, pad=11)
            if k == 0:
                ax.set_ylabel(("% of the mappable flank" if D_READS == "unique" else "% of the flank") +
                              "\n(0.25–5 kb) in consensus peaks", fontsize=FS_XS)
            S7._clean(ax)
    for m in MARKS:
        for ax in ax_m[m]:
            ax.set_ylim(0, D_YMAX if D_YMAX else (top_m[m] * 1.08 if top_m[m] > 0 else 1))
    lx = S7.AX4_L + S7.AX4_W + 0.015           # same x as the Supp Fig 8 legends
    hdr = lambda t: Line2D([], [], linestyle="none", marker="", label=t)   # noqa: E731
    handles = [hdr("parent")] + [Patch(facecolor=col_of.get(g, "#777777"), alpha=0.4, label=l)
                                 for g, l in D_GROUPS] + \
              [hdr(" "), hdr("evolved")] + [Patch(facecolor=col_of.get(g, "#777777"), alpha=1.0, label=l)
                                            for g, l in D_GROUPS]
    lg = fig.legend(handles=handles, loc="center left", bbox_to_anchor=(lx, 0.5), frameon=False,
                    fontsize=FS_XS - 0.5, labelspacing=0.3, handlelength=1.2, handletextpad=0.6)
    lg._legend_box.align = "left"
    for t in lg.get_texts():
        if t.get_text() in ("parent", "evolved"):
            t.set_fontweight("bold")


B_FLANKS = [("0.25-2.5kb", "o", "0.25–2.5 kb"), ("2.5-5kb", "^", "2.5–5 kb")]   # b: flank strata (one marker each)


def panel_b(fig):
    """ANCOVA after ~ before + group (reference = random TE junctions) per mark, genotype and flank stratum
    (B_FLANKS: near / far): group coefficient +- B_ERR; stars = model P (BH not applied here; < 0.05)."""
    if not _ok(fig, "anc"):
        return
    d = pd.read_csv(src("anc"), sep="\t")
    if "reference" in d.columns:
        d = d[d.reference == RANDOM]
    groups = ([NEW] if (d.term == NEW).any() else []) + [g for g, _ in OLD]
    labs = {g: l for g, l in A_GROUPS}
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    pos = {("WT", B_FLANKS[0][0]): 0.3, ("WT", B_FLANKS[1][0]): 0.1,
           ("+dim2", B_FLANKS[0][0]): -0.1, ("+dim2", B_FLANKS[1][0]): -0.3}
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.17 + k * 0.28, 0.17, 0.22, 0.64])
        for i, g in enumerate(groups):
            for gt in ("WT", "+dim2"):
                for fl, mk, _ in B_FLANKS:
                    r = d[(d.genotype == gt) & (d.mark == m) & (d.term == g) & (d.flank == fl)]
                    if not len(r):
                        continue
                    r = r.iloc[0]
                    y = len(groups) - 1 - i + pos[(gt, fl)]
                    lo_, hi_ = (r.coef - r.se, r.coef + r.se) if B_ERR == "se" else (r.ci_lo, r.ci_hi)
                    ax.plot([lo_, hi_], [y, y], color=gcol[gt], lw=0.7)
                    ax.scatter(r.coef, y, marker=mk, s=8, color=gcol[gt], edgecolor="black", lw=0.3, zorder=3)
                    if r.P < 0.05:
                        ax.text(1.0, y, _stars(r.P), transform=ax.get_yaxis_transform(), fontsize=FS_XS + 0.5,
                                ha="left", va="center", color=gcol[gt])
                    lims += [lo_, hi_]
        ax.axvline(0, color="grey", lw=0.4)
        for i in range(1, len(groups)):
            ax.axhline(len(groups) - 0.5 - i, color="#e6e6e6", lw=0.5, zorder=0)
        ax.set_ylim(-0.6, len(groups) - 0.4)
        ax.set_yticks(range(len(groups))[::-1], [labs[g] for g in groups] if k == 0 else [], fontsize=FS_XS)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=3)
        ax.set_xlabel(S7.ANCOVA_XLAB.format(ref="random TE junctions"), fontsize=FS_XS, labelpad=1)
        S7._clean(ax)
        axes.append(ax)
    if lims:
        L = max(abs(v) for v in lims if np.isfinite(v)) * 1.08
        for ax in axes:
            ax.set_xlim(-L, L)
    h = [Line2D([], [], ls="", marker="s", color=gcol[gt], markeredgecolor="black", markeredgewidth=0.3, markersize=3,
                label=lab) for gt, lab in (("WT", "WT"), ("+dim2", "+dim2"))] + \
        [Line2D([], [], ls="", marker=mk, color="#999999", markeredgecolor="black", markeredgewidth=0.3, markersize=3,
                label=f"flank {lab}") for _, mk, lab in B_FLANKS]
    fig.legend(handles=h, loc="upper right", ncol=4, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.995),
               handletextpad=0.2, columnspacing=0.8)


BODY_GROUPS = [(NEW, "new insertions\n(level in SC2)"), ("passenger: expressed, no 5mC gain", "expr., no gain"),
               ("passenger: expressed, 5mC gain", "expr., 5mC gain"), ("passenger: not expressed", "not expressed")]


def panel_body_ancova(fig, include_new=True):
    """TE body ANCOVA (genome z; CHIP_04): body_after ~ body_before + group, reference = matched other TEs, per mark;
    WT (blue) and +dim2 (yellow) coefficient +- 95 % CI, stars = BH P; right of each panel: WT vs +dim2 (group x
    genotype in one model over both genotypes, BH)."""
    if not _ok(fig, "banc"):
        return
    d = pd.read_csv(src("banc"), sep="\t")
    it = pd.read_csv(src("bint"), sep="\t") if os.path.exists(src("bint")) else pd.DataFrame()
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    goff = {"WT": 0.15, "+dim2": -0.15}
    col_of = {**GROUP_COL}
    groups = BODY_GROUPS if include_new else [(g, label) for g, label in BODY_GROUPS if g != NEW]
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.15 + k * 0.28, 0.2, 0.21, 0.6])
        for i, (g, _) in enumerate(groups):
            y0 = len(groups) - 1 - i
            for gt in ("WT", "+dim2"):
                r = d[(d.genotype == gt) & (d.mark == m) & (d.term == g)]
                if not len(r):
                    continue
                r = r.iloc[0]
                y = y0 + goff[gt]
                if g == NEW:
                    y = y0
                ax.plot([r.ci_lo, r.ci_hi], [y, y], color=gcol[gt], lw=0.8)
                ax.scatter(r.coef, y, marker="s", s=10, color=gcol[gt] if g != NEW else "white", edgecolor=gcol[gt]
                           if g == NEW else "black", lw=0.6 if g == NEW else 0.3, zorder=3)
                st = _stars(r.P_BH)
                if st != "n.s.":
                    ax.text(r.ci_hi, y, " " + st, ha="left", va="center", fontsize=FS_XS + 0.5, color=gcol[gt],
                            fontweight="bold")
                lims += [r.ci_lo, r.ci_hi]
            if len(it):
                q = it[(it.mark == m) & (it.group == g)]
                if len(q):
                    ax.text(1.03, y0, _stars(q.P_BH.iloc[0]), transform=ax.get_yaxis_transform(), ha="left",
                            va="center", fontsize=FS_XS + 0.5, color="black", fontweight="bold")
        ax.axvline(0, color="#4d4d4d", lw=0.6, ls="--")
        if include_new:
            ax.axhline(len(groups) - 1.5, color="#dddddd", lw=0.5)
        ax.set_ylim(-0.6, len(groups) - 0.4)
        ax.set_yticks(range(len(groups))[::-1], [l for _, l in groups] if k == 0 else [], fontsize=FS_XS)
        for (g, _), t in zip(groups, ax.get_yticklabels()):
            t.set_color(col_of.get(g, "#4d4d4d"))
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=3)
        ax.set_xlabel(S7.ANCOVA_XLAB.format(ref="matched TEs"), fontsize=FS_XS, labelpad=1)
        S7._clean(ax)
        axes.append(ax)
    L = S7.ANCOVA_XLIM or (max(abs(v) for v in lims if np.isfinite(v)) * 1.25 if lims else None)
    if L:
        for ax in axes:
            ax.set_xlim(-L, L)
    h = [Line2D([], [], ls="", marker="s", color=gcol[gt], markeredgecolor="black", markeredgewidth=0.3, markersize=3,
                label=lab) for gt, lab in (("WT", "WT: SC2 vs parent"), ("+dim2", "+dim2: SC1 vs parent"))]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.995),
               handletextpad=0.2, columnspacing=0.8)


G_BINS = [("0.25-2.5kb", "0.25–2.5"), ("2.5-5kb", "2.5–5"), ("5-7.5kb", "5–7.5"), ("7.5-10kb", "7.5–10"),
          ("10-15kb", "10–15")]
G_STAT = "mean"              # d: "mean" (± SE) or "median" (± bootstrap 95 % CI)


def _gstat(v, rng):
    v = v[np.isfinite(v)]
    if not len(v):
        return np.nan, np.nan, np.nan
    if G_STAT == "median":
        bs = np.median(rng.choice(v, (1000, len(v))), axis=1)
        return np.median(v), np.quantile(bs, 0.025), np.quantile(bs, 0.975)
    se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
    return v.mean(), v.mean() - se, v.mean() + se


G_RELATIVE = True            # d: plot each genotype's change relative to its all-genes change (removes genotype-wide
                             # / library shifts); False = raw change with the all-genes lines drawn


def panel_genes(fig):
    """gene body change (evolved - parent, genome z; CHIP_11) by distance of the gene to the nearest new insertion:
    WT (blue) and +dim2 (yellow, the same genes; sites empty there), G_STAT +- error, relative to all genes of the same
    genotype (G_RELATIVE); stars = WT vs +dim2 on the same genes (per-gene WT - +dim2 change vs all genes', MWU, BH)."""
    if not _ok(fig, "genes"):
        return
    t = pd.read_csv(src("genes"), sep="\t", low_memory=False)
    R = pd.read_csv(src("gtests"), sep="\t") if os.path.exists(src("gtests")) else pd.DataFrame()
    rng = np.random.default_rng(3)
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    xs = np.arange(len(G_BINS))
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.08 + k * 0.32, 0.3, 0.26, 0.52])
        for gt, o in (("WT", -0.06), ("+dim2", 0.06)):
            ag = _gstat(t[t.set == "all genes"][f"delta_{gt}_{m}"].to_numpy(float), rng)
            ref = ag[0] if G_RELATIVE else 0.0
            if not G_RELATIVE and np.isfinite(ag[0]):
                ax.axhline(ag[0], color=gcol[gt], lw=0.6, ls="--")
            v = np.array([_gstat(t[(t.set == "new insertion") & (t.bin == b)][f"delta_{gt}_{m}"].to_numpy(float),
                                 rng) for b, _ in G_BINS]) - ref
            ax.errorbar(xs + o, v[:, 0], yerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], fmt="o-", ms=3, lw=0.9,
                        elinewidth=0.6, capsize=0, color=gcol[gt], mfc=gcol[gt] if gt == "WT" else "white",
                        mec="black" if gt == "WT" else gcol[gt], mew=0.3 if gt == "WT" else 0.8,
                        zorder=3 if gt == "WT" else 2)
            lims += [x for x in v[:, 1:].ravel() if np.isfinite(x)]
        if len(R):
            for i, (b, _) in enumerate(G_BINS):
                r = R[(R.genotype == "WT-dim2") & (R.mark == m) & (R.bin == b)]
                if len(r) and np.isfinite(r.P_BH.iloc[0]):
                    ax.text(i, 1.01, _stars(r.P_BH.iloc[0]), transform=ax.get_xaxis_transform(), ha="center",
                            va="bottom", fontsize=FS_XS + 0.5)
        ax.axhline(0, color="grey", lw=0.5, ls="--" if G_RELATIVE else "-")
        ax.set_xticks(xs, [l for _, l in G_BINS], fontsize=FS_XS - 0.5)
        ax.set_xlim(-0.4, len(G_BINS) - 0.6)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=9)
        ax.set_xlabel("distance of the gene from the new insertion (kb)", fontsize=FS_XS, labelpad=2)
        if k == 0:
            ax.set_ylabel("gene body Δ (evolved − parent)\n" + ("− all genes (genome z)" if G_RELATIVE else
                          "(genome z)"), fontsize=FS_XS)
        else:
            ax.tick_params(labelleft=False)
        S7._clean(ax)
        axes.append(ax)
    if lims:
        L = max(abs(v) for v in lims) * 1.15
        for ax in axes:
            ax.set_ylim(-L, L)
    lab = "mean ± SE" if G_STAT == "mean" else "median ± bootstrap 95 % CI"
    h = [Line2D([], [], color=gcol["WT"], marker="o", ms=3, lw=0.9, mec="black", mew=0.3,
                label=f"WT: genes near new insertions ({lab})"),
         Line2D([], [], color=gcol["+dim2"], marker="o", ms=3, lw=0.9, mfc="white", mew=0.8,
                label="+dim2: the same genes (no insertion)")]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.995))
    n = R[(R.genotype == "WT-dim2") & (R.mark == MARKS[0])].set_index("bin").n_new if len(R) else pd.Series(dtype=float)


def panel_sites(fig):
    """per-site change (evolved - parent, genome z) in the SITE_FLANK flanks: boxes per group, WT (blue) and +dim2
    (yellow, the same parent-assembly sites; new insertions = empty sites); median line; above: rank-based tests vs the
    matched TEs (Mann-Whitney, BH; WT row blue, +dim2 row yellow) and WT vs +dim2 (per-site WT - +dim2 change vs the
    matched TEs', Mann-Whitney, BH; black)."""
    if not _ok(fig, "sites"):
        return
    s = pd.read_csv(src("sites"), sep="\t")
    rb = pd.read_csv(src("robust"), sep="\t") if os.path.exists(src("robust")) else pd.DataFrame()
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    pairs = {"WT": ("IPO323_WT_parent", "IPO323_WT_18C_R3_SC2"), "+dim2": ("IPO323_dim2_parent", "IPO323_dim2_18C_R2_SC1")}
    col_of = {**GROUP_COL, "other TEs": "#4d4d4d"}
    rng = np.random.default_rng(3)
    for k, m in enumerate(MARKS):
        ax = fig.add_axes([0.07 + k * 0.32, 0.24, 0.27, 0.52])
        allv = []
        for i, (g, _) in enumerate(SITE_GROUPS):
            q = s[s.group == g]
            for j, gt in enumerate(("WT", "+dim2")):
                par, ev = pairs[gt]
                v = (q[f"{m}_{ev}_{SITE_FLANK}"] - q[f"{m}_{par}_{SITE_FLANK}"]).dropna().to_numpy()
                if not len(v):
                    continue
                allv.append(v)
                x = i + (j - 0.5) * 0.36
                b = ax.boxplot(v, positions=[x], widths=0.3, showfliers=False, patch_artist=True,
                               medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.5),
                               capprops=dict(lw=0.5), boxprops=dict(lw=0.5))
                b["boxes"][0].set_facecolor(gcol[gt])
                b["boxes"][0].set_alpha(0.85)
                pts = v if len(v) <= 80 else rng.choice(v, 80, replace=False)
                ax.scatter(x + rng.uniform(-0.08, 0.08, len(pts)), pts, s=1.5, color=col_of.get(g, "#555555"),
                           lw=0, alpha=0.6, zorder=3)
            if len(rb) and g != "other TEs":
                r = rb[(rb.mark == m) & (rb.flank == SITE_FLANK) & (rb.group == g)]
                if len(r):
                    r = r.iloc[0]
                    for yy, colp, c_ in ((1.16, "P_MWU_WT_BH", gcol["WT"]), (1.09, "P_MWU_+dim2_BH", "#b08a00"),
                                         (1.02, "P_MWU_D_BH", "black")):
                        p = r.get(colp, np.nan)
                        st = _stars(p) if np.isfinite(p) else ""
                        ax.text(i, yy, st, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                                fontsize=FS_XS - 1.5, color=c_)
        if allv:
            a_ = np.concatenate(allv)
            lo, hi = np.quantile(a_, SITE_CLIP)
            L = max(abs(lo), abs(hi)) * 1.1
            ax.set_ylim(-L, L)
        ax.axhline(0, color="grey", lw=0.4)
        ax.set_xticks(range(len(SITE_GROUPS)), [l for _, l in SITE_GROUPS], fontsize=FS_XS - 1)
        for t_, (g, _) in zip(ax.get_xticklabels(), SITE_GROUPS):
            t_.set_color(col_of.get(g, "black"))
        ax.set_xlim(-0.6, len(SITE_GROUPS) - 0.4)
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=18)
        if k == 0:
            ax.set_ylabel(f"Δ per site, flank {SITE_FLANK.replace('-', '–')}\n(evolved − parent, genome z)",
                          fontsize=FS_XS)
        S7._clean(ax)
    h = [Patch(facecolor=gcol[gt], label=lab) for gt, lab in (("WT", "WT: SC2 − parent"),
                                                               ("+dim2", "+dim2: SC1 − parent"))]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, fontsize=FS_XS, bbox_to_anchor=(0.99, 0.995))


def _fig3():
    """Fig 3 module, now only for the windows_z extra (panel_e).  The ANCOVA panel
    that this figure publishes was moved into this script; nothing on the page
    reaches into Fig 3 any more."""
    import Fig3 as F3
    if not getattr(F3, "_supp_ready", False):
        F3.SRC = SRC
        F3.build_page_source()
        F3._supp_ready = True
    return F3


# --- panel a -------------------------------------------------------------- #
# Constants and helper carried over with panel_anc_matched.  GROUP_COL above
# already resolves every group this panel draws to the same colour Fig 3 used
# (new insertion sig(14), the three passenger groups sig(3)/sig(6)/sig(13),
# random junctions #9a9a9a), so no palette changes with the move.
OTHER = "other TEs"
D_COL = {"gene": "#9f5691"}
F_FLANKS = [("0.25-2.5kb", "o", "0.25\u20132.5 kb"), ("2.5-5kb", "^", "2.5\u20135 kb")]
F_SHOW_RANDOM = False        # the random TE junction row, off as on the Fig 3 diagnostic


def _gcol(g):
    return {**GROUP_COL, OTHER: "#4d4d4d", **D_COL}.get(g, "#555555")


def panel_anc_matched(fig, show_within=True):
    """a: flank ANCOVA vs matched TE edges, WT and +dim2, near / far flank; right: WT vs
    +dim2 interaction.  Moved here from Fig3.panel_f, where it was only ever drawn as a
    diagnostic: this is a page panel of this figure, so it belongs in this script."""
    if not os.path.exists(src("anc")):
        return
    d = pd.read_csv(src("anc"), sep="\t")
    if show_within and "P_BH" not in d.columns:
        raise ValueError("Flank ANCOVA P_BH is missing; rerun CHIP_04_flanks.py")
    it = pd.read_csv(src("fint"), sep="\t") if os.path.exists(src("fint")) else pd.DataFrame()
    if "reference" not in d.columns:
        d["reference"] = RANDOM
    rows = [(NEW, "new insertions\n(+dim2: empty sites)")] + OLD[::-1] + \
        ([(RANDOM, "random TE junctions")] if F_SHOW_RANDOM else [])
    gcol = {"WT": style.COL_MINUS, "+dim2": style.COL_PLUS}
    pos = {("WT", F_FLANKS[0][0]): 0.27, ("WT", F_FLANKS[1][0]): 0.09,
           ("+dim2", F_FLANKS[0][0]): -0.09, ("+dim2", F_FLANKS[1][0]): -0.27}
    axes, lims = [], []
    for k, m in enumerate(MARKS):
        F_W = (S7.AX4_W - 2 * 0.055 - 0.035) / 3      # same x geometry as Supp Fig 8/9;
        F_STEP = F_W + 0.055                          # 0.035 at the end for the interaction stars
        ax = fig.add_axes([S7.AX4_L + k * F_STEP, 0.2, F_W, 0.58])
        for i, (g, _) in enumerate(rows):
            for gt in ("WT", "+dim2"):
                for fl, mk, _ in F_FLANKS:
                    r = d[(d.genotype == gt) & (d.mark == m) & (d.term == g) & (d.reference == OTHER) &
                          (d.flank == fl)]
                    if not len(r):
                        continue
                    r = r.iloc[0]
                    y = len(rows) - 1 - i + pos[(gt, fl)]
                    col = gcol[gt]
                    ax.plot([r.ci_lo, r.ci_hi], [y, y], color=col, lw=0.7)
                    ax.scatter(r.coef, y, marker=mk, s=9, color=col, edgecolor="black", lw=0.3, zorder=3)
                    if show_within:
                        st = _stars(r.P_BH)
                        if st and st != "n.s.":
                            ax.text(r.ci_hi, y, " " + st, ha="left", va="center", fontsize=FS_XS,
                                    color=col, fontweight="bold")
                    lims += [r.ci_lo, r.ci_hi]
            if len(it):                                         # line 3: WT vs +dim2 (near / far)
                lab = []
                for fl, mk, _ in F_FLANKS:
                    q = it[(it.mark == m) & (it.group == g) & (it.flank == fl)]
                    lab.append(_stars(q.P_BH.iloc[0]) or "–" if len(q) else "")
                ax.text(1.02, len(rows) - 1 - i, " / ".join(lab), transform=ax.get_yaxis_transform(), ha="left",
                        va="center", fontsize=FS_XS - 1, color="black")
        ax.axvline(0, color="grey", lw=0.4)
        ax.set_ylim(-0.6, len(rows) - 0.4)
        if len(it):
            ax.text(1.02, len(rows) - 0.55, "WT vs\n+dim2", transform=ax.get_yaxis_transform(),
                    ha="left", va="bottom", fontsize=FS_XS - 1, fontweight="bold", linespacing=0.95)
        ax.set_yticks(range(len(rows))[::-1], [l for _, l in rows] if k == 0 else [], fontsize=FS_XS)
        for (g, _), t in zip(rows, ax.get_yticklabels()):
            t.set_color(_gcol(g))
        ax.tick_params(labelsize=FS_XS)
        ax.set_title(m, fontsize=FS_S, pad=3)
        ax.set_xlabel(S7.ANCOVA_XLAB.format(ref="matched TE edges"), fontsize=FS_XS, labelpad=1)
        S7._clean(ax)
        axes.append(ax)
    if lims:
        L = max(abs(v) for v in lims if np.isfinite(v)) * (1.25 if show_within else 1.08)
        for ax in axes:
            ax.set_xlim(-L, L)
    h = [Line2D([], [], ls="", marker="s", color=gcol[gt], markeredgecolor="black", markeredgewidth=0.3, markersize=3,
                label=lab) for gt, lab in (("WT", "WT: SC2 vs parent"), ("+dim2", "+dim2: SC1 vs parent"))] + \
        [Line2D([], [], ls="", marker=mk, color="#999999", markeredgecolor="black", markeredgewidth=0.3, markersize=3,
                label=f"flank {lab}") for _, mk, lab in F_FLANKS]
    lg = fig.legend(handles=h, loc="center left", ncol=1, frameon=False, fontsize=FS_XS,
                    bbox_to_anchor=(S7.AX4_L + S7.AX4_W + 0.015, 0.5), labelspacing=0.35,
                    handlelength=1.2, handletextpad=0.4)
    lg._legend_box.align = "left"


def panel_windows_z(fig):
    F3 = _fig3()
    keep = F3.E_SRC, F3.E_LAYOUT
    F3.E_SRC, F3.E_LAYOUT = "win", "side"
    F3.panel_e(fig)
    F3.E_SRC, F3.E_LAYOUT = keep


def panel_dim2(fig):
    _delta_panel(fig, "+dim2", B_GROUPS, "+dim2 18C R2 SC1 − +dim2 parent, parental TE copies only (no new insertions); "
                 "mean ± SE per 500-bp window")


PANELS = {"a": (panel_anc_matched, (PAGE_W, ROW_H["a"])), "b": (panel_c, (PAGE_W, ROW_H["b"]))}
ROWS = [("a", "a"), ("b", "b")]
EXTRA = {"windows_z": (panel_windows_z, (PAGE_W, 64)),     # Fig 3d in genome z (removed from the page)
         "body_ancova": (panel_body_ancova, (PAGE_W, 44)),      # now Supp Fig 7d
         "genes": (panel_genes, (PAGE_W, 52)),                  # genes by distance to new insertions (removed)
         "sites": (panel_sites, (PAGE_W, 54)),                 # per-site change (removed from the page)
         "b_flank_random": (panel_b, (PAGE_W, 46)),            # flank ANCOVA vs random junctions, near / far
         "dim2": (panel_dim2, (PAGE_W, 56)),               # not in the page: +dim2 / WT window panels (old a)
         "WTwindows": (panel_a, (PAGE_W, 56))}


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
    fig = plt.figure(figsize=(PAGE_W * MM, sum(ROW_H.values()) * MM))
    rows = fig.subfigures(len(ROWS), 1, height_ratios=[ROW_H[r] for r, _ in ROWS], hspace=0.0)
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