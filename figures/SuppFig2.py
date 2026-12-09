#!/usr/bin/env python3
"""Supplementary Figure 2 — new SNPs in the evolved lines (formerly SuppFigSNP.py).

  a  sequencing depth vs number of new SNPs per population (log y); colour = dim2 status, marker = strain.
     Depth = DEPTH_COL of pacbio_samples.tsv (mean nuclear depth of the BAM used for SNP calling)
  b  substitution classes (C>T/G>A, T>C/A>G, transversions) per evolved sample, as proportions; n on top
  c  context of C>T/G>A SNPs per sample: 3' context (CpN) and trinucleotide (5'-N C N-3'), and % of C>T/G>A SNPs
     inside TEs (observed vs expected). Three heatmap versions (C_VERSIONS; C_VERSION goes into the full figure,
     all three are saved as SuppFig2c_v1/_v2/_v3):
       v1 colour = % of C>T/G>A SNPs (white -> pink), numbers = %
       v2 colour = %, numbers = number of SNPs
       v3 colour = log2(observed / expected) (light green -> white -> pink), numbers = number of SNPs
  d  trinucleotide spectrum per line: bar = mean % of replicates, dots = replicates, line = expected
     (extra panel: drawn on its own, not part of the full figure, which is a | b above c)

Samples shown: SAMPLE_TYPES (default: T27 populations, as in the earlier version). c shows samples with
>= MIN_N_CONTEXT C>T/G>A SNPs (the others are listed under the panel); d shows lines where every shown
replicate has >= MIN_N_CONTEXT.

Two steps:
  1. source data : FINAL/local/out/SNP_*.tsv -> figures/source_data/SuppFig2/SuppFig2{a,b,c,d}_*.tsv (subset only)
  2. plots       : each panel from its own source data -> figures/output/SuppFig2{a,b,c,d}.pdf/.png; full figure
                   (a | b above c, 183 mm wide) -> figures/output/SuppFig2.pdf/.png
Usage:
  python SuppFig2.py               rebuild source data (if FINAL/local/out exists) and draw all panels
  python SuppFig2.py --panel b     one panel from the existing source data
  python SuppFig2.py --source-only
Upstream: FINAL/local/SNP_01_context.py.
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
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style                                                      # shared colours (figures/style.py)

FIG = "SuppFig2"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")
MM = 1 / 25.4

# ---- style (Nature Communications: Arial/Helvetica, 5-7 pt)
FS_L, FS_M, FS_S, FS_XS = 8, 8, 7, 6
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
                     "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False})
STATUS_COLORS = {"-dim2": style.COL_MINUS, "+dim2": style.COL_PLUS}
CLASSES = ["ts_CT_GA", "ts_TC_AG", "tv"]
CLASS_COLORS = {"ts_CT_GA": style.sig(6), "ts_TC_AG": style.sig(8), "tv": style.sig(13)}
CLASS_LABELS = {"ts_CT_GA": "C>T / G>A", "ts_TC_AG": "T>C / A>G", "tv": "transversions"}
CONTEXTS = ["CpA", "CpC", "CpG", "CpT"]
CONTEXT_COLORS = {"CpA": style.sig(6), "CpC": style.sig(1), "CpG": style.sig(13), "CpT": style.sig(9)}
TRINUCS = [f"{a}C{b}" for b in "ACGT" for a in "ACGT"]          # grouped by 3' base
DIVERGING = LinearSegmentedColormap.from_list("div", [style.sig(14), style.HEAT_MID, style.HEAT_POS])   # light green #92c051
EXPECTED_COLOR = style.GREY_MID

# ---- parameters
SAMPLE_TYPES = ["population"]          # add "single colony" to include the re-isolated colonies
MIN_N_CONTEXT = 10                     # min C>T/G>A SNPs for a sample in b / per replicate in c
LOG2_LIM = 3.0                         # colour limit for log2(obs/exp)
# c: heatmap versions (colour, numbers in the cells); C_VERSION is used in the full figure, all three are also
#    drawn as SuppFig2c_v1/_v2/_v3 for comparison
C_VERSIONS = {"v1": ("pct", "pct"),    # colour = % of C>T/G>A SNPs, numbers = %
              "v2": ("pct", "n"),      # colour = %, numbers = number of SNPs
              "v3": ("log2", "n")}     # colour = log2(observed / expected), numbers = number of SNPs
C_VERSION = "v1"
PCT_CMAP = LinearSegmentedColormap.from_list("pct", ["#ffffff", style.HEAT_POS])   # white -> pink
# plot order: (strain, genotype as in pacbio_samples.tsv, dim2 status, natural state?)
LINE_ORDER = [("IPO323", "WT", "-dim2", True), ("IPO323", "+dim2", "+dim2", False),
              ("3D7", "WT", "-dim2", True), ("3D7", "+dim2", "+dim2", False),
              ("IR0126B", "WT", "+dim2", True), ("IR0126B", "Δdim2", "-dim2", False),
              ("IR0148B", "WT", "+dim2", True), ("IR0148B", "Δdim2", "-dim2", False)]
STRAINS = ["IPO323", "3D7", "IR0126B", "IR0148B"]
SIZES = {"a": (63 * MM, 62 * MM), "b": (120 * MM, 62 * MM)}

FILES = {"a": "SuppFig2a_depth_vs_SNPs.tsv", "b": "SuppFig2b_classes.tsv", "c_ctx": "SuppFig2c_context3.tsv",
         "c_tri": "SuppFig2c_trinuc.tsv", "c_te": "SuppFig2c_TE.tsv", "d": "SuppFig2d_trinuc.tsv"}
DEPTH_COL = "snpbam_mean_depth_nuclear"   # a: mean nuclear depth of the BAM used for SNP calling (pacbio_samples.tsv)


def src(key):
    return os.path.join(SRC, FILES[key])


# =====================================================================================================
# 1. source data
# =====================================================================================================
def order_samples(df):
    idx = {(s, g): i for i, (s, g, _, _) in enumerate(LINE_ORDER)}
    df = df[df.type.isin(SAMPLE_TYPES)].copy()
    df["line_idx"] = [idx[(s, g)] for s, g in zip(df.strain, df.genotype)]
    return df.sort_values(["line_idx", "replicate", "sample"]).drop(columns="line_idx")


def build_source():
    os.makedirs(SRC, exist_ok=True)
    cls = order_samples(pd.read_csv(f"{LOCAL_OUT}/SNP_per_sample_classes.tsv", sep="\t"))
    cls.to_csv(src("b"), sep="\t", index=False)
    smp = pd.read_csv(f"{FIGURE_INPUTS}/data/09_PacBio/FINAL/pacbio_samples.tsv", sep="\t").set_index("sample")
    dep = cls[["strain", "genotype", "dim2_status", "type", "replicate", "sample", "n_snps"]].copy()
    dep["depth"] = dep["sample"].map(pd.to_numeric(smp[DEPTH_COL], errors="coerce"))
    dep.to_csv(src("a"), sep="\t", index=False, float_format="%.4g")
    order_samples(pd.read_csv(f"{LOCAL_OUT}/SNP_context_per_sample.tsv", sep="\t")) \
        .to_csv(src("c_ctx"), sep="\t", index=False, float_format="%.6g")
    tri = order_samples(pd.read_csv(f"{LOCAL_OUT}/SNP_trinuc_per_sample.tsv", sep="\t"))
    tri.to_csv(src("c_tri"), sep="\t", index=False, float_format="%.6g")
    order_samples(pd.read_csv(f"{LOCAL_OUT}/SNP_TE_per_sample.tsv", sep="\t")) \
        .to_csv(src("c_te"), sep="\t", index=False, float_format="%.6g")
    ok = tri.groupby(["strain", "genotype"]).n_CT_GA.min() >= MIN_N_CONTEXT
    keep = {k for k, v in ok.items() if v}
    tri[[(s, g) in keep for s, g in zip(tri.strain, tri.genotype)]] \
        .to_csv(src("d"), sep="\t", index=False, float_format="%.6g")
    print(f"Source data -> {SRC}")


# =====================================================================================================
# 2. panels
# =====================================================================================================
def line_x():
    pos, x = {}, 0.0
    for i, (s, g, _, _) in enumerate(LINE_ORDER):
        if i and LINE_ORDER[i - 1][0] != s:
            x += 0.6
        pos[(s, g)] = x
        x += 1.0
    return pos


STRAIN_MARKERS = {"IPO323": "o", "3D7": "s", "IR0126B": "^", "IR0148B": "D"}


def panel_a(fig):
    d = pd.read_csv(src("a"), sep="\t")
    ax = fig.add_subplot(111)
    for r in d.itertuples():
        ax.scatter(r.depth, max(r.n_snps, 0.8), s=16, marker=STRAIN_MARKERS[r.strain],
                   color=STATUS_COLORS[r.dim2_status], edgecolor="black", lw=0.4, zorder=3)
    ax.set_yscale("log")
    ax.set_xlabel("mean sequencing depth (x)", fontsize=FS_M)
    ax.set_ylabel("new SNPs per population", fontsize=FS_M)
    ax.tick_params(labelsize=FS_S)
    h = [Line2D([], [], ls="", marker=STRAIN_MARKERS[s], mfc="white", mec="black", mew=0.4, ms=4,
                label=style.strain_label(s)) for s in STRAINS] + \
        [Line2D([], [], ls="", marker="o", mfc=STATUS_COLORS[st], mec="black", mew=0.4, ms=4, label=st.replace("-", "−"))
         for st in ("-dim2", "+dim2")]
    ax.set_ylim(0.6, 2e4)                     # headroom above the data for the legend
    ax.legend(handles=h, frameon=False, fontsize=FS_S, loc="upper left", ncol=3, handlelength=1.0,
              labelspacing=0.3, columnspacing=0.6, handletextpad=0.3)
    fig.subplots_adjust(left=0.22, right=0.97, top=0.9, bottom=0.22)


def panel_b(fig):
    d = pd.read_csv(src("b"), sep="\t")
    lx = line_x()
    ax = fig.add_subplot(111)
    for (s, g), dd in d.groupby(["strain", "genotype"], sort=False):
        offs = (np.arange(len(dd)) - (len(dd) - 1) / 2) * 0.3
        for o, r in zip(offs, dd.itertuples()):
            xx = lx[(s, g)] + o
            n = r.n_ts_CT_GA + r.n_ts_TC_AG + r.n_tv
            if n == 0:
                ax.text(xx, 0.02, "0", ha="center", va="bottom", fontsize=FS_XS)
                continue
            low = n < MIN_N_CONTEXT
            bottom = 0.0
            for c in CLASSES:
                f = getattr(r, f"n_{c}") / n
                ax.bar(xx, f, 0.27, bottom=bottom, color=CLASS_COLORS[c], alpha=0.35 if low else 1.0,
                       edgecolor="white", lw=0.3, zorder=2)
                bottom += f
            ax.text(xx, 1.01, str(int(n)), ha="center", va="bottom", fontsize=FS_XS, rotation=90,
                    color="dimgrey" if low else "black")
    ax.set_xticks([lx[(s, g)] for s, g, _, _ in LINE_ORDER])
    ax.set_xticklabels([g for _, g, _, _ in LINE_ORDER], fontsize=FS_S)
    for s in STRAINS:
        xs = [lx[(ss, g)] for ss, g, _, _ in LINE_ORDER if ss == s]
        ax.annotate(style.strain_label(s), xy=(np.mean(xs), 0), xycoords=("data", "axes fraction"), xytext=(0, -14),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_M, fontweight="bold")
    ax.set_xlim(min(lx.values()) - 0.6, max(lx.values()) + 0.6)
    ax.set_ylim(0, 1.15)
    ax.set_yticks([0, 0.5, 1])
    ax.tick_params(axis="y", labelsize=FS_S)
    ax.set_ylabel("proportion of new SNPs", fontsize=FS_M)
    ax.legend(handles=[Patch(fc=CLASS_COLORS[c], label=CLASS_LABELS[c]) for c in CLASSES]
              + [Patch(fc="grey", alpha=0.35, label=f"n < {MIN_N_CONTEXT}")],
              frameon=False, fontsize=FS_S, loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1.2)
    fig.subplots_adjust(left=0.1, right=0.78, top=0.9, bottom=0.22)


def _log2(x):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.clip(np.log2(np.asarray(x, dtype=float)), -LOG2_LIM, LOG2_LIM)


def _heat(ax, oe, pct, n, xlabels, title, norm, color_by, numbers):
    if color_by == "pct":
        im = ax.imshow(pct, cmap=PCT_CMAP, norm=norm, aspect="auto")
    else:
        im = ax.imshow(_log2(oe), cmap=DIVERGING, norm=norm, aspect="auto")
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, rotation=90 if len(xlabels) > 6 else 0, fontsize=FS_S)
    ax.set_title(title, loc="left", fontsize=FS_M, pad=3)
    for i in range(oe.shape[0]):
        for j in range(oe.shape[1]):
            if np.isfinite(pct[i, j]):
                val = pct[i, j] if numbers == "pct" else n[i, j]
                ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=FS_XS,
                        color=("white" if pct[i, j] > 60 else "black") if color_by == "pct" else
                        ("white" if abs(_log2([oe[i, j]])[0]) > 2 else "black"))
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    return im


def b_samples():
    ctx = pd.read_csv(src("c_ctx"), sep="\t")
    shown = ctx[ctx.n_CT_GA >= MIN_N_CONTEXT].drop_duplicates("sample")
    return shown, ctx


def panel_c(fig, version=None):
    color_by, numbers = C_VERSIONS[version or C_VERSION]
    shown, ctx = b_samples()
    tri = pd.read_csv(src("c_tri"), sep="\t")
    te = pd.read_csv(src("c_te"), sep="\t").set_index("sample")
    smp = list(shown["sample"])
    labels = [f"{style.strain_label(r.strain)} {r.genotype} {r.replicate}" for r in shown.itertuples()]
    norm = Normalize(vmin=0, vmax=100) if color_by == "pct" else TwoSlopeNorm(vmin=-LOG2_LIM, vcenter=0, vmax=LOG2_LIM)
    gs = fig.add_gridspec(1, 4, width_ratios=[1.5, 4.2, 1.6, 0.1], wspace=0.08, left=0.19, right=0.92,
                          top=0.87, bottom=0.25)
    ax_a = fig.add_subplot(gs[0])
    ax_b = fig.add_subplot(gs[1], sharey=ax_a)
    ax_c = fig.add_subplot(gs[2], sharey=ax_a)
    cax = fig.add_subplot(gs[3])
    fig.text(0.03, 0.985, "C>T / G>A transitions only (samples with ≥ %d)" % MIN_N_CONTEXT, fontsize=FS_M,
             fontweight="bold", ha="left", va="top", color="black")
    c_oe = ctx.pivot(index="sample", columns="context", values="OE").reindex(index=smp, columns=CONTEXTS)
    c_pc = ctx.pivot(index="sample", columns="context", values="pct").reindex(index=smp, columns=CONTEXTS)
    c_n = ctx.pivot(index="sample", columns="context", values="n").reindex(index=smp, columns=CONTEXTS)
    im = _heat(ax_a, c_oe.to_numpy(), c_pc.to_numpy(), c_n.to_numpy(), CONTEXTS, "3' context", norm, color_by,
               numbers)
    ax_a.set_yticks(range(len(labels)))
    ax_a.set_yticklabels(labels, fontsize=FS_S)
    for t, st in zip(ax_a.get_yticklabels(), shown.dim2_status):
        t.set_color(STATUS_COLORS[st])
    t_oe = tri.pivot(index="sample", columns="trinuc", values="OE").reindex(index=smp, columns=TRINUCS)
    t_pc = tri.pivot(index="sample", columns="trinuc", values="pct").reindex(index=smp, columns=TRINUCS)
    t_n = tri.pivot(index="sample", columns="trinuc", values="n").reindex(index=smp, columns=TRINUCS)
    _heat(ax_b, t_oe.to_numpy(), t_pc.to_numpy(), t_n.to_numpy(), TRINUCS, "trinucleotide (5'–C–3')", norm,
          color_by, numbers)
    plt.setp(ax_b.get_yticklabels(), visible=False)
    for k in range(1, 4):
        ax_b.axvline(4 * k - 0.5, color="black", lw=0.6)
    tt = te.reindex(smp)
    yy = np.arange(len(smp))
    ax_c.barh(yy, tt.exp_pct_in_TE, height=0.6, color=EXPECTED_COLOR, label="expected (C/G in TEs)")
    for y, expected in zip(yy, tt.exp_pct_in_TE):
        ax_c.text(expected / 2, y, f"{expected:.1f}", ha="center", va="center", fontsize=FS_XS)
    ax_c.scatter(tt.pct_in_TE, yy, c=[STATUS_COLORS[s] for s in shown.dim2_status], s=14, zorder=3,
                 edgecolor="black", lw=0.4, label="observed")
    for xv in (50, 100):                       # reference lines at 50 % and 100 %
        ax_c.axvline(xv, color=style.GREY_LINK, ls="--", lw=0.6, zorder=1)
    ax_c.set_xlim(0, 102)
    ax_c.set_xticks([0, 50, 100])
    ax_c.tick_params(axis="x", labelsize=FS_S)
    ax_c.set_xlabel("C>T/G>A SNPs in TEs (%)", fontsize=FS_S)
    ax_c.set_title("TE overlap", loc="left", fontsize=FS_M, pad=3)
    plt.setp(ax_c.get_yticklabels(), visible=False)
    ax_c.tick_params(axis="y", length=0)
    ax_c.legend(frameon=False, fontsize=FS_XS, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
                handlelength=1.0, columnspacing=0.8, borderaxespad=0.0)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("% of C>T/G>A SNPs" if color_by == "pct" else "log2(observed / expected)", fontsize=FS_S)
    cb.ax.tick_params(labelsize=FS_S)


def c_size():
    shown, _ = b_samples()
    return 183 * MM, (len(shown) * 4.2 + 45) * MM


def panel_d(fig):
    d = pd.read_csv(src("d"), sep="\t")
    lines = [(s, g, st) for s, g, st, _ in LINE_ORDER if ((d.strain == s) & (d.genotype == g)).any()]
    if not lines:
        fig.text(0.5, 0.5, f"no line with >= {MIN_N_CONTEXT} C>T/G>A SNPs in every replicate", ha="center")
        return
    axes = np.atleast_1d(fig.subplots(len(lines), 1, sharex=True, sharey=True, gridspec_kw={"hspace": 0.45}))
    xs = np.arange(len(TRINUCS))
    for ax, (s, g, st) in zip(axes, lines):
        dd = d[(d.strain == s) & (d.genotype == g)]
        piv = dd.pivot(index="trinuc", columns="replicate", values="pct").reindex(TRINUCS)
        expv = dd.groupby("trinuc").exp_pct.first().reindex(TRINUCS)
        ax.bar(xs, piv.mean(axis=1), 0.75, color=[CONTEXT_COLORS["Cp" + t[2]] for t in TRINUCS], zorder=2)
        for j, rep in enumerate(piv.columns):
            ax.scatter(xs + (j - (len(piv.columns) - 1) / 2) * 0.18, piv[rep], s=4, color="black", zorder=3, lw=0)
        ax.hlines(expv, xs - 0.375, xs + 0.375, color="black", lw=0.8, zorder=4)
        ax.set_title(f"{style.strain_label(s)} {g}", loc="left", fontsize=FS_M, color=STATUS_COLORS[st], pad=2)
        ax.set_ylabel("% SNPs", fontsize=FS_S)
        ax.tick_params(axis="y", labelsize=FS_S)
        for k in range(1, 4):
            ax.axvline(4 * k - 0.5, color=style.GREY_LIGHT, lw=0.6, zorder=1)
    axes[-1].set_xticks(xs)
    axes[-1].set_xticklabels(TRINUCS, rotation=90, fontsize=FS_S)
    h = [Patch(fc=CONTEXT_COLORS[c], label=f"{c}") for c in CONTEXTS] + \
        [Line2D([], [], color="black", lw=0.8, label="expected"),
         Line2D([], [], ls="", marker="o", color="black", ms=2, label="replicate")]
    axes[0].legend(handles=h, frameon=False, fontsize=FS_S, loc="upper left", bbox_to_anchor=(1.0, 1.0),
                   handlelength=1.2)
    fig.subplots_adjust(left=0.1, right=0.8, top=0.95, bottom=0.12)


def d_size():
    if not os.path.exists(src("d")):
        return 120 * MM, 60 * MM
    d = pd.read_csv(src("d"), sep="\t")
    n = len(d.groupby(["strain", "genotype"]))
    return 120 * MM, (max(n, 1) * 24 + 18) * MM


PANELS = {"a": (panel_a, lambda: SIZES["a"]), "b": (panel_b, lambda: SIZES["b"]), "c": (panel_c, c_size),
          "d": (panel_d, d_size)}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, size = PANELS[p]
    fig = plt.figure(figsize=size())
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_full():
    wa, ha = SIZES["a"]
    wb, _ = SIZES["b"]
    _, hc = c_size()
    fig = plt.figure(figsize=(183 * MM, ha + hc))
    r1, r2 = fig.subfigures(2, 1, height_ratios=[ha, hc], hspace=0.0)
    sa, sb = r1.subfigures(1, 2, width_ratios=[wa, 183 * MM - wa], wspace=0.0)
    for sf, fn, lab in ((sa, panel_a, "a"), (sb, panel_b, "b"), (r2, panel_c, "c")):
        fn(sf)
        sf.text(0.004, 0.995, lab, fontsize=9, fontweight="bold", va="top", ha="left")
    save(fig, FIG)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANELS))
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    if a.panel:
        draw_panel(a.panel)
        return
    if os.path.isdir(LOCAL_OUT) and os.path.exists(f"{LOCAL_OUT}/SNP_per_sample_classes.tsv"):
        build_source()
    else:
        print(f"{LOCAL_OUT}/SNP_*.tsv not found -> using existing source data in {SRC}")
    if a.source_only:
        return
    for p in PANELS:
        draw_panel(p)
    for v in C_VERSIONS:                              # panel c versions for comparison
        fig = plt.figure(figsize=c_size())
        panel_c(fig, v)
        save(fig, f"{FIG}c_{v}")
    draw_full()


if __name__ == "__main__":
    sys.exit(main())