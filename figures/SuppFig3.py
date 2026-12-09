#!/usr/bin/env python3
"""Supplementary Figure 3 — evolved lines (18 C): 5mC, sequencing depth and TE calls

  a  genome-wide mean CpG methylation per line: parent (open diamond), population replicates (dots) and their
     mean (bar)
  b  sequencing depth vs number of novel TE insertions per population (TE_total = pbsv + TrEMOLO only, gains);
     colour = dim2 status, marker = strain. Depth = DEPTH_COL of pacbio_samples.tsv
  c  population frequency of the novel TE insertions (gains, INS/DUP), one panel per line, replicates pooled, same
     y axis for all. Three caller groups as side-by-side bars (counts) in each frequency bin; broken y axis (same
     break in all panels): lower segment scaled to the calls >= C_BREAK_FREQ % and all pbsv calls, upper segment
     for the tall low-frequency TrEMOLO bins; n per group in each panel: TrEMOLO only (all parent-filtered calls), shared
     (pbsv + TrEMOLO; pbsv VAF), pbsv only incl. pbsv joint only (pbsv VAF / joint-call VAF). Dashed line = 5 %
     support cut-off used for the counts (TrEMOLO only)
  d  novel TE calls per replicate by caller (pbsv + TrEMOLO / pbsv only / TrEMOLO only), populations and, where
     sequenced, the single colony of the same replicate (bar next to it, labelled SC); gains solid, losses (DEL)
     hatched; number = all TE calls

Two steps:
  1. source data : FINAL/local/out/* -> figures/source_data/SuppFig3/SuppFig3{a,b,c,d}_*.tsv (subset / reshape only)
  2. plots       : each panel from its own source data -> figures/output/SuppFig3{a,b,c,d}.pdf/.png and the full
                   figure (183 mm wide: a | b, c, d) -> figures/output/SuppFig3.pdf/.png
Usage:
  python SuppFig3.py               rebuild source data (if FINAL/local/out exists) and draw all panels + figure
  python SuppFig3.py --panel c     one panel from the existing source data
  python SuppFig3.py --source-only
Upstream: FINAL/local/EV_01_postevol_5mC.py (a), TE_00_inputs.py + TE_01_SV_TE.py (b-d; local/out/TE/),
          data/09_PacBio/FINAL/pacbio_samples.tsv (b: depth).
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
FIGURE_INPUTS_ROOT selects prepared external figure inputs.
"""
import os
import sys
import argparse
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style                                                      # shared colours (figures/style.py)

FIG = "SuppFig3"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
TE_OUT = os.path.join(LOCAL_OUT, "TE")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")
MM = 1 / 25.4

LINES = [("IPO323", "WT", "-dim2"), ("IPO323", "+dim2", "+dim2"), ("3D7", "WT", "-dim2"), ("3D7", "+dim2", "+dim2"),
         ("IR0126B", "WT", "+dim2"), ("IR0126B", "Δdim2", "-dim2"), ("IR0148B", "WT", "+dim2"),
         ("IR0148B", "Δdim2", "-dim2")]
GENO_NORM = {"WT": "WT", "+dim2": "+dim2", "-dim2": "Δdim2", "Δdim2": "Δdim2"}

# ---- style
FS_L, FS_M, FS_S, FS_XS, FS_PANEL = 8, 8, 7, 6, 9
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
                     "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False})
STATUS_COLORS = {"-dim2": style.COL_MINUS, "+dim2": style.COL_PLUS}
JOINT_CALLER = "pbsv joint only (low support)"
FREQ_COLORS = {**style.CALLER_COLORS, JOINT_CALLER: style.CALLER_JOINT}
CALLERS = list(style.CALLER_COLORS)
DEL_HATCH = "////"

# ---- parameters / layout (mm)
DEPTH_COL = "mean_depth_nuclear"       # b: mean nuclear depth of the mapping used for pbsv / TrEMOLO (pacbio_samples.tsv)
FREQ_BINS = 10 ** (np.arange(0, 13) * np.log10(5) / 4)   # c: 12 equal log-width bins, 5 % is an edge (last bin cut at 100 %)
C_BARS = "stacked"                     # c: "stacked" (one bar per bin) or "grouped" (3 bars side by side per bin)
C_STACK_ORDER = ["shared (pbsv + TrEMOLO)", "pbsv only (incl. joint only)", "TrEMOLO only"]   # bottom -> top
C_YSCALE = "log"                          # c: "log" (counts, log y axis) or "broken" (counts, linear with a broken axis)
C_BREAK_FREQ = 5.0                     # c: lower y segment scaled to calls at >= this frequency (and all pbsv calls)
COUNT_CUTOFF = 5.0                     # c: dashed line (TE_01 TREMOLO_MIN_VAF)
C_GROUPS = {"TrEMOLO only": ["TrEMOLO only"],                      # c: caller groups (label -> callers in the table)
            "shared (pbsv + TrEMOLO)": ["pbsv + TrEMOLO"],
            "pbsv only (incl. joint only)": ["pbsv only", JOINT_CALLER]}
C_GROUP_COLORS = {"TrEMOLO only": style.CALLER_COLORS["TrEMOLO only"],
                  "shared (pbsv + TrEMOLO)": style.CALLER_COLORS["pbsv + TrEMOLO"],
                  "pbsv only (incl. joint only)": style.CALLER_COLORS["pbsv only"]}
W_A, H_ROW1, H_C, H_D = 105, 64, 78, 55   # a width (b gets the rest); row heights a | b, c, d
PAGE_W = 183
STRAIN_MARKERS = {"IPO323": "o", "3D7": "s", "IR0126B": "^", "IR0148B": "D"}
NAME_MAP = {"2_IPO323+dim2_18C_T27_R3": "2_IPO323_+dim2_18C_T27_R3",       # v2 name -> name used by TE_01
            "4_IR0126B_-dim2_c101_18C_T27_R2": "4_IR0126B_-dim2_18C_T27_R2",
            "4_IR0126B_-dim2_c101_18C_T27_R3": "4_IR0126B_-dim2_18C_T27_R3"}

FILES = {"a": "SuppFig3a_5mC_genomewide.tsv", "b": "SuppFig3b_depth_vs_TEs.tsv", "c": "SuppFig3c_TE_frequency.tsv",
         "d": "SuppFig3d_TE_callers.tsv"}
TE_COLS = [f"{k} | {d}" for d in ("gain", "DEL") for k in CALLERS]


def src(key):
    return os.path.join(SRC, FILES[key])


def line_index(strain, geno):
    return [(s, g) for s, g, _ in LINES].index((strain, GENO_NORM[geno]))


# =====================================================================================================
# 1. source data
# =====================================================================================================
def build_source():
    os.makedirs(SRC, exist_ok=True)
    p = f"{LOCAL_OUT}/EV_5mC_per_sample.tsv"
    if os.path.exists(p):
        m = pd.read_csv(p, sep="\t")
        m = m[m["type"].isin(["population"]) | (m["sample"] == m.parent)].copy()
        m["genotype"] = m.genotype.map(GENO_NORM)
        m["role"] = np.where(m["sample"] == m.parent, "parent", "population")
        m["replicate"] = np.where(m.role == "parent", "", m["sample"].str.extract(r"_(R\d)")[0])
        m["line_idx"] = [line_index(s, g) for s, g in zip(m.strain, m.genotype)]
        m.sort_values(["line_idx", "role", "replicate"])[
            ["strain", "genotype", "dim2_status", "role", "replicate", "sample", "parent", "mean_meth", "n_cpg"]] \
            .to_csv(src("a"), sep="\t", index=False, float_format="%.4g")
    else:
        print(f"  a: {p} missing (run EV_01_postevol_5mC.py)")

    p = f"{TE_OUT}/05.T27_TE_callers.tsv"
    if os.path.exists(p):
        c = pd.read_csv(p, sep="\t")
        c["genotype"] = c.genotype.map(GENO_NORM)
        c["sample_type"] = np.where(c.sample_type.astype(str).str.startswith("pop"), "population", "single colony")
        c["line_idx"] = [line_index(s, g) for s, g in zip(c.strain, c.genotype)]
        c = c.sort_values(["line_idx", "replicate", "sample_type"])
        c[["sample", "sample_type", "strain", "genotype", "replicate"] + TE_COLS] \
            .to_csv(src("d"), sep="\t", index=False)
        # b — populations: depth vs TE insertions
        pops = c[c.sample_type == "population"].copy()
        smp = pd.read_csv(f"{FIGURE_INPUTS}/data/09_PacBio/FINAL/pacbio_samples.tsv", sep="\t")
        smp["sample_te"] = smp["sample"].map(lambda x: NAME_MAP.get(x, x))
        dep = smp.set_index("sample_te")[DEPTH_COL]
        st = smp.set_index("sample_te")["dim2_status"]
        pops["depth"] = pops["sample"].map(pd.to_numeric(dep, errors="coerce"))
        pops["dim2_status"] = pops["sample"].map(st)
        pops["n_TE_insertions"] = pops[[f"{k} | gain" for k in CALLERS]].sum(axis=1)
        pops[["sample", "strain", "genotype", "dim2_status", "replicate", "depth", "n_TE_insertions"]] \
            .to_csv(src("b"), sep="\t", index=False, float_format="%.4g")
    else:
        print(f"  b, d: {p} missing (run TE_01_SV_TE.py)")

    p = f"{TE_OUT}/05.T27_TE_freq.tsv"
    if os.path.exists(p):
        f = pd.read_csv(p, sep="\t")
        f = f[f["dir"] == "gain"].copy()
        f["genotype"] = f.genotype.map(GENO_NORM)
        f["line_idx"] = [line_index(s, g) for s, g in zip(f.strain, f.genotype)]
        f.sort_values(["line_idx", "replicate", "caller"]).drop(columns="line_idx") \
            .to_csv(src("c"), sep="\t", index=False, float_format="%.4g")
    else:
        print(f"  c: {p} missing (run TE_01_SV_TE.py)")
    print(f"Source data -> {SRC}")


# =====================================================================================================
# 2. panels
# =====================================================================================================
def _missing(fig, key):
    fig.text(0.5, 0.5, f"{FILES[key]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def panel_a(fig):
    if not os.path.exists(src("a")):
        return _missing(fig, "a")
    d = pd.read_csv(src("a"), sep="\t")
    ax = fig.add_subplot(111)
    pos, x, mids, prev = {}, 0.0, {}, None
    for s, g, _ in LINES:
        if not ((d.strain == s) & (d.genotype == g)).any():
            continue
        if prev is not None and prev != s:
            x += 0.5
        pos[(s, g)] = x
        mids.setdefault(s, []).append(x)
        prev, x = s, x + 1.0
    rng = np.random.default_rng(0)
    for (s, g), xx in pos.items():
        dd = d[(d.strain == s) & (d.genotype == g)]
        stt = dd.dim2_status.iloc[0]
        pop = dd[dd.role == "population"]
        par = dd[dd.role == "parent"]
        ax.bar(xx, pop.mean_meth.mean(), 0.7, color=STATUS_COLORS[stt], edgecolor="black", lw=0.4, zorder=2)
        ax.scatter(xx + rng.uniform(-0.15, 0.15, len(pop)), pop.mean_meth, s=6, color="black", lw=0, zorder=3)
        ax.scatter([xx] * len(par), par.mean_meth, s=16, marker="D", facecolor="white", edgecolor="black",
                   lw=0.6, zorder=4)
    ax.set_xticks(list(pos.values()))
    ax.set_xticklabels([g for _, g in pos], rotation=90, fontsize=FS_S)
    for s, xx in mids.items():
        ax.annotate(style.strain_label(s), xy=(np.mean(xx), 0), xycoords=("data", "axes fraction"), xytext=(0, -34),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_S)
    ax.set_ylabel("genome-wide CpG\nmethylation (%)", fontsize=FS_M)
    ax.tick_params(axis="y", labelsize=FS_S)
    ax.legend(handles=[Line2D([], [], ls="", marker="D", mfc="white", mec="black", ms=3.5, label="parent"),
                       Line2D([], [], ls="", marker="o", color="black", ms=2, label="population"),
                       Patch(fc="white", ec="black", lw=0.4, label="mean of populations")],
              frameon=False, fontsize=FS_S, loc="upper left", handlelength=1.0)
    ax.set_ylim(0, d.mean_meth.max() * 1.45)
    fig.subplots_adjust(left=0.17, right=0.98, top=0.93, bottom=0.36)


def panel_b(fig):
    if not os.path.exists(src("b")):
        return _missing(fig, "b")
    d = pd.read_csv(src("b"), sep="\t")
    ax = fig.add_subplot(111)
    for r in d.itertuples():
        ax.scatter(r.depth, r.n_TE_insertions, s=16, marker=STRAIN_MARKERS[r.strain],
                   color=STATUS_COLORS.get(r.dim2_status, "grey"), edgecolor="black", lw=0.4, zorder=3)
    ax.set_xlabel("mean sequencing depth (x)", fontsize=FS_M)
    ax.set_ylabel("novel TE insertions\nper population", fontsize=FS_M)
    ax.tick_params(labelsize=FS_S)
    ax.set_ylim(0, max(d.n_TE_insertions.max(), 1) * 1.45)
    h = [Line2D([], [], ls="", marker=STRAIN_MARKERS[s], mfc="white", mec="black", mew=0.4, ms=4,
                label=style.strain_label(s)) for s in STRAIN_MARKERS] + \
        [Line2D([], [], ls="", marker="o", mfc=STATUS_COLORS[st], mec="black", mew=0.4, ms=4,
                label=st.replace("-", "−")) for st in ("-dim2", "+dim2")]
    ax.legend(handles=h, frameon=False, fontsize=FS_XS, loc="upper left", ncol=3, handlelength=1.0,
              labelspacing=0.3, columnspacing=0.6, handletextpad=0.3)
    fig.subplots_adjust(left=0.2, right=0.97, top=0.93, bottom=0.3)


def _c_counts(d):
    """{(strain, genotype): {group: counts per frequency bin}} and n per group."""
    edges = np.log10(FREQ_BINS)
    out, ns = {}, {}
    for s, g, _ in LINES:
        dd = d[(d.strain == s) & (d.genotype == g)]
        out[(s, g)], ns[(s, g)] = {}, {}
        for lab, callers in C_GROUPS.items():
            v = np.log10(dd.loc[dd.caller.isin(callers), "freq_pct"].clip(lower=FREQ_BINS[0], upper=100))
            out[(s, g)][lab] = np.histogram(v, bins=edges)[0]
            ns[(s, g)][lab] = len(v)
    return out, ns


def panel_c(fig):
    """Counts per frequency bin, broken y axis (same limits in all panels): the lower segment is scaled to the
    calls at >= C_BREAK_FREQ % (and all pbsv calls), the upper segment shows the tall low-frequency bins."""
    if not os.path.exists(src("c")):
        return _missing(fig, "c")
    d = pd.read_csv(src("c"), sep="\t").dropna(subset=["freq_pct"])
    counts, ns = _c_counts(d)
    edges = np.log10(FREQ_BINS)
    if C_BARS == "stacked":                                         # scale on the stacked totals
        counts_scale = {k: {"total": sum(v.values())} for k, v in counts.items()}
    else:
        counts_scale = counts
    lo_bins = 10 ** edges[1:] <= C_BREAK_FREQ * 1.01               # bins below the count cut-off (5.01 % edge incl.)
    low_max = max([1] + [h[~lo_bins].max() for c in counts_scale.values() for h in c.values()] +
                  [c[lab].max() for c in counts.values() for lab in C_GROUPS if lab != "TrEMOLO only"])
    y_low = np.ceil(low_max * 1.25 / 5) * 5
    all_max = max(h.max() for c in counts_scale.values() for h in c.values())
    broken = C_YSCALE == "broken" and all_max > y_low
    if broken:
        tall = [v for c in counts_scale.values() for h in c.values() for v in h if v > y_low]
        y_top = (np.floor(min(tall) * 0.85 / 10) * 10, all_max * 1.08)
    ticks = [1, 2, 5, 10, 20, 50, 100]
    outer = fig.add_gridspec(2, 4, hspace=0.5, wspace=0.18, left=0.06, right=0.82, top=0.93, bottom=0.13)
    w = np.diff(edges) / 3
    first_low = None
    for i, (s, g, _) in enumerate(LINES):
        if broken:
            sub = outer[i // 4, i % 4].subgridspec(2, 1, height_ratios=[1, 3], hspace=0.08)
            ax_t = fig.add_subplot(sub[0])
            ax = fig.add_subplot(sub[1], sharex=ax_t)
            pair = (ax_t, ax)
        else:
            ax = fig.add_subplot(outer[i // 4, i % 4])
            ax_t, pair = None, (ax,)
        first_low = first_low or ax
        if C_BARS == "stacked":                                  # one bar per bin, groups stacked (C_STACK_ORDER)
            bottom = np.zeros(len(edges) - 1)
            x0 = 10 ** (edges[:-1] + 0.06 * np.diff(edges))
            wd = 10 ** (edges[1:] - 0.06 * np.diff(edges)) - x0
            for lab in C_STACK_ORDER:
                h = counts[(s, g)][lab]
                for a in pair:
                    a.bar(x0, h, width=wd, bottom=bottom, align="edge", color=C_GROUP_COLORS[lab], lw=0)
                bottom = bottom + h
        else:
            for k, lab in enumerate(C_GROUPS):                  # grouped bars: 3 thin bars per frequency bin
                h = counts[(s, g)][lab]
                x0 = 10 ** (edges[:-1] + w * k)
                for a in pair:
                    a.bar(x0, h, width=10 ** (edges[:-1] + w * (k + 1)) - x0, align="edge",
                          color=C_GROUP_COLORS[lab], lw=0)
        for a in pair:
            a.set_xscale("log")
            a.set_xlim(FREQ_BINS[0], 100)
            a.axvline(COUNT_CUTOFF, color="black", ls="--", lw=0.6)
            a.tick_params(labelsize=FS_XS)
        if C_YSCALE == "log":
            with warnings.catch_warnings():               # panels without calls: nothing to log-scale (harmless)
                warnings.simplefilter("ignore", UserWarning)
                ax.set_yscale("log")
            ax.set_ylim(0.7, all_max * 1.6)
            ax.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
            ax.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1000"]))
            ax.yaxis.set_minor_formatter(NullFormatter())
        else:
            ax.set_ylim(0, y_low)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FixedFormatter([str(t) for t in ticks]))
        ax.xaxis.set_minor_formatter(NullFormatter())
        head = ax_t if broken else ax
        if broken:
            ax_t.set_ylim(*y_top)
            ax_t.spines["bottom"].set_visible(False)
            ax_t.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
            ax_t.yaxis.set_major_locator(FixedLocator([int(all_max // 100 * 100)]))
            kw = dict(transform=ax_t.transAxes, color="black", clip_on=False, lw=0.6)
            ax_t.plot([-0.03, 0.03], [-0.06, 0.06], **kw)       # break marks
            kw["transform"] = ax.transAxes
            ax.plot([-0.03, 0.03], [0.98, 1.02], **kw)
        if i % 4:
            for a in pair:
                a.tick_params(axis="y", labelleft=False)
        head.set_title(f"{style.strain_label(s)} {g}", loc="left", fontsize=FS_S, pad=2)
        for j, lab in enumerate(C_GROUPS):
            ax.text(0.98, 0.97 - 0.1 * j, f"n = {ns[(s, g)][lab]}", transform=ax.transAxes, ha="right", va="top",
                    fontsize=FS_XS, color=C_GROUP_COLORS[lab])
        if i >= 4:
            ax.set_xlabel("population frequency (%)", fontsize=FS_S)
        if i % 4 == 0:
            ax.set_ylabel("TE insertions", fontsize=FS_S)
        if i == 3:
            h_ = [Patch(fc=C_GROUP_COLORS[lab], label=lab) for lab in C_GROUPS] + \
                 [Line2D([], [], color="black", ls="--", lw=0.6, label=f"{COUNT_CUTOFF:g}% count cut-off")]
            head.legend(handles=h_, frameon=False, fontsize=FS_XS, loc="upper left", bbox_to_anchor=(1.04, 1.0),
                        handlelength=1.0)


def panel_d(fig):
    if not os.path.exists(src("d")):
        return _missing(fig, "d")
    d = pd.read_csv(src("d"), sep="\t")
    ax = fig.add_subplot(111)
    xs, x, prev, mids, xlab = [], 0.0, None, {}, []
    for r in d.itertuples():
        line, rep = (r.strain, r.genotype), r.replicate
        if prev is not None:
            if line != prev[0]:
                x += 0.8
            elif rep != prev[1]:
                x += 0.3
        xs.append(x)
        has_pop = ((d.strain == r.strain) & (d.genotype == r.genotype) & (d.replicate == rep) &
                   (d.sample_type == "population")).any()
        xlab.append(rep if r.sample_type == "population" else ("SC" if has_pop else f"{rep} SC"))
        mids.setdefault(line, []).append(x)
        prev, x = (line, rep), x + 1.0
    sc = (d.sample_type == "single colony").to_numpy()
    bottom = np.zeros(len(d))
    for dr in ("gain", "DEL"):
        for c in CALLERS:
            v = d[f"{c} | {dr}"].to_numpy()
            ax.bar(xs, v, 0.8, bottom=bottom, color=style.CALLER_COLORS[c], edgecolor="white", lw=0.3,
                   hatch=DEL_HATCH if dr == "DEL" else None, zorder=2)
            bottom += v
    for xx, t, is_sc in zip(xs, bottom, sc):
        ax.text(xx, t + max(bottom.max(), 1) * 0.015, str(int(t)), ha="center", va="bottom", fontsize=FS_XS,
                color="dimgrey" if is_sc else "black")
    ax.set_xticks(xs)
    ax.set_xticklabels(xlab, fontsize=FS_XS)
    for t, is_sc in zip(ax.get_xticklabels(), sc):
        if is_sc:
            t.set_color("dimgrey")
    ax.tick_params(axis="x", length=0)
    strain_x = {}
    for (s, g), xx in mids.items():                      # genotype under each line, strain once under its lines
        ax.annotate(g, xy=(np.mean(xx), 0), xycoords=("data", "axes fraction"), xytext=(0, -10),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_XS)
        strain_x.setdefault(s, []).extend(xx)
    for s, xx in strain_x.items():
        ax.annotate(style.strain_label(s), xy=(np.mean(xx), 0), xycoords=("data", "axes fraction"), xytext=(0, -18),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_XS)
    ax.set_xlim(-0.7, xs[-1] + 0.7)
    ax.set_ylim(0, bottom.max() * 1.15 if bottom.max() else 1)
    ax.set_ylabel("novel TE calls", fontsize=FS_M)
    ax.tick_params(axis="y", labelsize=FS_S)
    ax.legend(handles=[Patch(fc=style.CALLER_COLORS[c], label=c) for c in CALLERS] +
              [Patch(fc="white", ec="grey", label="gain (INS/DUP)"),
               Patch(fc="white", ec="grey", hatch=DEL_HATCH, label="loss (DEL)")],
              frameon=False, fontsize=FS_XS, loc="upper right", ncol=2, handlelength=1.0)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.93, bottom=0.25)


PANELS = {"a": (panel_a, (W_A * MM, H_ROW1 * MM)), "b": (panel_b, ((PAGE_W - W_A) * MM, H_ROW1 * MM)),
          "c": (panel_c, (PAGE_W * MM, H_C * MM)), "d": (panel_d, (PAGE_W * MM, H_D * MM))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, size = PANELS[p]
    fig = plt.figure(figsize=size)
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_full():
    fig = plt.figure(figsize=(PAGE_W * MM, (H_ROW1 + H_C + H_D) * MM))
    r1, r2, r3 = fig.subfigures(3, 1, height_ratios=[H_ROW1, H_C, H_D], hspace=0.0)
    sa, sb = r1.subfigures(1, 2, width_ratios=[W_A, PAGE_W - W_A], wspace=0.0)
    for sf, fn, lab in ((sa, panel_a, "a"), (sb, panel_b, "b"), (r2, panel_c, "c"), (r3, panel_d, "d")):
        fn(sf)
        sf.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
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
    else:
        print(f"{LOCAL_OUT} not found -> using existing source data in {SRC}")
    if a.source_only:
        return
    for p in PANELS:
        draw_panel(p)
    draw_full()


if __name__ == "__main__":
    sys.exit(main())