#!/usr/bin/env python3
"""Figure 1 — panels c-g (a-b are made elsewhere; the full page leaves the top TOP_RESERVED_MM empty for them)

  c  mean CpG methylation genome-wide (left) and at TE loci (right) in the four parental pairs:
     complementation (WT -dim2 -> +dim2: IPO323, 3D7) | deletion (WT +dim2 -> dim2 deletion: IR0126B, IR0148B);
     arrows WT -> mutant; circle = no functional dim2, triangle = functional dim2
  d  change in genome-wide CpG methylation after evolution (T27 population - its parent, % points);
     bar = mean of replicates, dots = replicates
  e  novel SVs per T27 population replicate, by type: TE insertions (pbsv; TrEMOLO only), TE deletions, and
     the non-TE SVs by pbsv type
  f  TE insertions in the T27 population and the single colony of the same replicate (four lines with single
     colonies): per sample, calls shared with the other sample vs unique to it
  g  frequency of the novel TE calls with > 2 reads (read filter only, no frequency cut-off) in the populations vs
     the single colonies, IPO323 WT (replicates pooled): KDE per sample type (linear 0-100 %, reflected at the edges);
     dotted lines = the frequency cut-offs (5 % populations, 50 % single colonies) -> shows why the colony
     cut-off is needed (colony calls are bimodal: low-frequency calls + fixed insertions at ~100 %)

Two steps, as for the supplementary figures:
  1. source data : FINAL/local/out/*  ->  figures/source_data/Fig1/Fig1<panel>_*.tsv (only subsetting / reshaping)
  2. plots       : each panel drawn ONLY from its source-data file -> figures/output/Fig1<panel>.pdf/.png, and the
                   page (183 x 247 mm, top part empty for a-b) -> figures/output/Fig1.pdf/.png

Usage:
  python Fig1.py                 rebuild source data (if FINAL/local/out exists) and draw all panels + the page
  python Fig1.py --panel d       draw one panel from the existing source data
  python Fig1.py --source-only   only rebuild the source data
Upstream: FINAL/local/5mC_01_parent_contexts.py (c), EV_01_postevol_5mC.py (d),
          TE_00_inputs.py + TE_01_SV_TE.py (e-g; tables in local/out/TE/).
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
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from scipy.stats import gaussian_kde
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style                                                      # shared colours (figures/style.py)

FIG = "Fig1"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
TE_OUT = os.path.join(LOCAL_OUT, "TE")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")

STRAIN_ORDER = ["IPO323", "3D7", "IR0126B", "IR0148B"]
WT_DIM2_STATUS = {"IPO323": "-dim2", "3D7": "-dim2", "IR0126B": "+dim2", "IR0148B": "+dim2"}
# evolved lines: (strain, genotype label, dim2 status); genotype labels normalised to WT / +dim2 / Δdim2
LINES = [("IPO323", "WT", "-dim2"), ("IPO323", "+dim2", "+dim2"), ("3D7", "WT", "-dim2"), ("3D7", "+dim2", "+dim2"),
         ("IR0126B", "WT", "+dim2"), ("IR0126B", "Δdim2", "-dim2"), ("IR0148B", "WT", "+dim2"),
         ("IR0148B", "Δdim2", "-dim2")]
GENO_NORM = {"WT": "WT", "+dim2": "+dim2", "-dim2": "Δdim2", "Δdim2": "Δdim2"}
# TE_01 line prefixes of the lines with single colonies -> (strain, genotype)
SC_LINES = {"1_IPO323-WT": ("IPO323", "WT"), "2_IPO323_+dim2": ("IPO323", "+dim2"),
            "3_IR0126B-WT": ("IR0126B", "WT"), "4_IR0126B_-dim2": ("IR0126B", "Δdim2")}
G_LINE = "1_IPO323-WT"            # g: frequency density for this line

# ---- style: MetBrewer Signac; Nature Communications artwork specs (Arial/Helvetica, 5-7 pt, panel letters 8 pt bold)
FS_L, FS_M, FS_S, FS_XS, FS_PANEL = 7, 7, 6, 5, 8
COL_MINUS, COL_PLUS, COL_LINK = style.COL_MINUS, style.COL_PLUS, style.GREY_LINK   # -dim2, +dim2, arrows
STATUS_COLORS = {"-dim2": COL_MINUS, "+dim2": COL_PLUS}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
MM = 1 / 25.4

# ---- page layout (mm): width 183 (double column), height 247 (max page); top part left empty for a-b
PAGE_W, PAGE_H, TOP_RESERVED_MM = 183, 247, 120
ROW_H = {"c": 42, "de": 44, "fg": 41}            # heights of the three rows below the reserved part: c | d e | f g
W_C = PAGE_W / 2                                 # width of c (left half of its row; right half left empty)
W_D = 62                                         # width of d (e gets the rest of the row)
W_LEFT = 112                                     # width of f (g gets the rest of the row)

# ---- panel parameters
COMPLEMENTED = ["IPO323", "3D7"]  # WT -dim2, mutant = +dim2 (complementation)
DELETED = ["IR0126B", "IR0148B"]  # WT +dim2, mutant = dim2 deletion
SV_CATS = list(style.SV_COLORS)   # e: stacking order (bottom -> top)
G_BW_PCT = 3.0                    # g: KDE bandwidth (% points, linear frequency)

FILES = {"c": "Fig1c_CpG_methylation_genomewide_TE.tsv", "d": "Fig1d_delta_5mC_populations.tsv",
         "e": "Fig1e_novel_SVs_per_replicate.tsv", "f": "Fig1f_TE_pop_vs_SC.tsv",
         "g": "Fig1g_TE_frequency_pop_vs_SC.tsv"}


def src(key):
    return os.path.join(SRC, FILES[key])


def line_index(strain, geno):
    return [(s, g) for s, g, _ in LINES].index((strain, GENO_NORM[geno]))


# =====================================================================================================
# 1. source data
# =====================================================================================================
def build_source():
    os.makedirs(SRC, exist_ok=True)
    # c — per strain x genotype: mean CpG methylation over all nuclear CpG sites (genome-wide) and over the CpG sites
    #     inside TE loci (Earl Grey BED minus CDS), from 5mC_01
    g = pd.read_csv(f"{LOCAL_OUT}/5mC_parent_genomewide_perCpG.tsv", sep="\t")
    g["experiment"] = np.where(g.strain.isin(COMPLEMENTED), "complementation", "deletion")
    g = g.rename(columns={"mean_meth": "genomewide_mean_meth", "n_cpg": "genomewide_n_cpg"})
    g[["strain", "experiment", "genotype", "role", "genomewide_n_cpg", "genomewide_mean_meth", "te_n_cpg",
       "te_mean_meth"]].to_csv(src("c"), sep="\t", index=False, float_format="%.4g")

    # d — populations: genome-wide mean CpG methylation of the sample and its parent, and the difference
    p = f"{LOCAL_OUT}/EV_5mC_per_sample.tsv"
    if os.path.exists(p):
        m = pd.read_csv(p, sep="\t")
        m = m[m["type"] == "population"].copy()
        m["genotype"] = m.genotype.map(GENO_NORM)
        m["replicate"] = m["sample"].str.extract(r"_(R\d)")[0]
        m["line_idx"] = [line_index(s, g_) for s, g_ in zip(m.strain, m.genotype)]
        m.sort_values(["line_idx", "replicate"])[
            ["strain", "genotype", "dim2_status", "replicate", "sample", "parent", "parent_mean_meth", "mean_meth",
             "delta_mean_meth"]].to_csv(src("d"), sep="\t", index=False, float_format="%.4g")
    else:
        print(f"  d: {p} missing (run EV_01_postevol_5mC.py)")

    # e — novel SVs per population replicate by category
    need = [f"{TE_OUT}/03.T27_18C_summary.tsv", f"{TE_OUT}/05.T27_novel_SVs_TE.tsv", f"{TE_OUT}/05.T27_TE_callers.tsv"]
    if all(os.path.exists(x) for x in need):
        summ = pd.read_csv(need[0], sep="\t")
        sv = pd.read_csv(need[1], sep="\t")
        cal = pd.read_csv(need[2], sep="\t")
        cal = cal[cal.sample_type.astype(str).str.startswith("pop")].set_index("sample")
        is_te = sv.te_category != "not TE"
        sv["cat"] = np.select([is_te & sv.type.isin(["INS", "DUP"]), is_te & (sv.type == "DEL"),
                               sv.type.isin(["INS", "DEL", "DUP", "INV", "BND"])],
                              ["TE insertion (pbsv)", "TE deletion", sv.type], default="other")
        cnt = sv.groupby(["sample", "cat"]).size().unstack(fill_value=0)
        rows = []
        for r in summ.itertuples():
            row = {"strain": r.strain, "genotype": GENO_NORM[r.genotype], "dim2_status": r.dim2_status,
                   "replicate": r.replicate, "sample": r.sample}
            for c in SV_CATS:
                row[c] = int(cnt.loc[r.sample, c]) if r.sample in cnt.index and c in cnt.columns else 0
            tr = cal.loc[r.sample] if r.sample in cal.index else None
            row["TE insertion (TrEMOLO only)"] = int(tr["TrEMOLO only | gain"]) if tr is not None else 0
            row["TE deletion"] += int(tr["TrEMOLO only | DEL"]) if tr is not None else 0
            rows.append(row)
        e = pd.DataFrame(rows)
        e["line_idx"] = [line_index(s, g_) for s, g_ in zip(e.strain, e.genotype)]
        e.sort_values(["line_idx", "replicate"]).drop(columns="line_idx") \
            .to_csv(src("e"), sep="\t", index=False)
    else:
        print("  e: TE tables missing (run TE_00_inputs.py and TE_01_SV_TE.py)")

    # f — per replicate: TE calls shared between the population and the single colony, population only, SC only;
    #     replicates with only one sequenced sample: all of its calls in that sample's "only" category
    p_sh, p_pc = f"{TE_OUT}/05.T27_TE_pop_SC_shared.tsv", f"{TE_OUT}/05.T27_TE_pop_vs_SC_calls.tsv"
    if os.path.exists(p_sh) and os.path.exists(p_pc):
        sh = pd.read_csv(p_sh, sep="\t").set_index(["line", "replicate"])
        pc = pd.read_csv(p_pc, sep="\t")
        smp = pd.read_csv(f"{FIGURE_INPUTS}/data/09_PacBio/FINAL/pacbio_samples.tsv", sep="\t")
        smp = smp[smp["type"].isin(["population", "single colony"])].copy()
        smp["genotype"] = smp.genotype.map(GENO_NORM)
        smp["replicate"] = smp["sample"].str.extract(r"_(R\d)")[0]
        line_of = {v: k for k, v in SC_LINES.items()}
        rows = []
        for line, (s_, g_) in SC_LINES.items():
            here = smp[(smp.strain == s_) & (smp.genotype == g_)]
            for rp in sorted(here.replicate.unique()):
                types = set(here.loc[here.replicate == rp, "type"])
                row = {"line": line, "strain": s_, "genotype": g_, "replicate": rp,
                       "samples": "population + single colony" if len(types) == 2 else f"{next(iter(types))} only"}
                if (line, rp) in sh.index:
                    r = sh.loc[(line, rp)]
                    row.update({"shared": int(r["shared"]), "population only": int(r["pop only"]),
                                "single colony only": int(r["SC only"])})
                else:
                    q = pc[(pc.line == line) & (pc.replicate == rp)]
                    row.update({"shared": 0, "population only": int((q.sample_type == "pop").sum()),
                                "single colony only": int((q.sample_type == "SC").sum())})
                rows.append(row)
        pd.DataFrame(rows).to_csv(src("f"), sep="\t", index=False)
    else:
        print(f"  f: {p_sh} / {p_pc} missing (run TE_01_SV_TE.py)")

    # g — every novel TE call of G_LINE (population and single colony), before the read / frequency filters:
    #     not in the parent (pbsv: joint call; TrEMOLO: no parent TE call within 10 bp), not a TrEMOLO duplicate of
    #     a joint-only pbsv call; kept = passes the filters used for all counts
    p = f"{TE_OUT}/03.T27_18C_TE_calls.tsv"
    if os.path.exists(p):
        pc = pd.read_csv(p, sep="\t")
        pc = pc[(pc.line == G_LINE) & pc.novel.astype(bool) & ~pc.dup_of_joint.astype(bool)].copy()
        pc["replicate"] = pc["sample"].str.extract(r"_(R\d)")[0]
        pc[["line", "replicate", "sample_type", "sample", "chrom", "pos", "caller", "svtype", "TE_family", "freq_pct",
            "reads", "min_freq_pct", "min_reads", "kept"]].to_csv(src("g"), sep="\t", index=False)
    else:
        print(f"  g: {p} missing (run TE_00_inputs.py)")
    print(f"Source data -> {SRC}")


# =====================================================================================================
# 2. panels (each reads only its own source-data file)
# =====================================================================================================
def _missing(fig, key):
    fig.text(0.5, 0.5, f"{FILES[key]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def _line_x(lines, gap=0.5):
    """x position per (strain, genotype) and per strain centre."""
    pos, x, mids = {}, 0.0, {}
    for i, (s, g) in enumerate(lines):
        if i and lines[i - 1][0] != s:
            x += gap
        pos[(s, g)] = x
        mids.setdefault(s, []).append(x)
        x += 1.0
    return pos, {s: np.mean(v) for s, v in mids.items()}


C_XMAX = 50                       # c: same x axis (0-50 %, ticks every 10) for genome-wide and TE loci; the axis runs to
                                  #    C_XMAX + 2 so markers at ~50 % (3D7 +dim2 at TE loci: 50.2 %) are not cut
C_ROWS = [("IPO323", 0.0), ("3D7", 1.0), ("IR0126B", 2.6), ("IR0148B", 3.6)]   # y positions (top -> bottom)


def _arrow_panel(ax, v, xmax, xlabel, show_y):
    """One row per strain: arrow from WT to the mutant along the x axis (CpG methylation)."""
    for s, y in C_ROWS:
        g_wt = WT_DIM2_STATUS[s]
        g_mut = "+dim2" if g_wt == "-dim2" else "-dim2"
        xw, xm = v[(s, g_wt)], v[(s, g_mut)]
        ax.annotate("", xy=(xm, y), xytext=(xw, y), arrowprops=dict(arrowstyle="-|>", color=COL_LINK, lw=0.9,
                    mutation_scale=6, shrinkA=3.5, shrinkB=3.5), zorder=2)
        for xx, gg in ((xw, g_wt), (xm, g_mut)):
            plus = gg == "+dim2"
            ax.scatter(xx, y, s=18 if plus else 16, marker="^" if plus else "o",
                       color=COL_PLUS if plus else COL_MINUS, edgecolor="black", linewidths=0.4, zorder=3)
    ax.axhline(1.8, color="#cccccc", lw=0.6)
    ax.set_yticks([y for _, y in C_ROWS])
    if show_y:
        ax.set_yticklabels([style.strain_label(s) for s, _ in C_ROWS], fontsize=FS_S)
        for t, (s, _) in zip(ax.get_yticklabels(), C_ROWS):
            t.set_color(STATUS_COLORS[WT_DIM2_STATUS[s]])
        for txt, yc in (("complementation", 0.5), ("deletion", 3.1)):
            ax.annotate(txt, xy=(0, yc), xycoords=("axes fraction", "data"), xytext=(-34, 0),
                        textcoords="offset points", rotation=90, ha="center", va="center", fontsize=FS_XS)
    else:
        ax.set_yticklabels([])
    ax.set_ylim(4.1, -0.5)
    ax.set_xlim(0, xmax)
    ax.set_xticks(np.arange(0, C_XMAX + 1, 10))
    ax.tick_params(axis="x", labelsize=FS_S)
    ax.set_xlabel(xlabel, fontsize=FS_M)
    ax.spines[["top", "right"]].set_visible(False)


def panel_c(fig):
    d = pd.read_csv(src("c"), sep="\t")
    axl, axr = fig.subplots(1, 2, gridspec_kw={"wspace": 0.12})
    gw = {(r.strain, r.genotype): r.genomewide_mean_meth for r in d.itertuples()}
    te = {(r.strain, r.genotype): r.te_mean_meth for r in d.itertuples()}
    _arrow_panel(axl, gw, C_XMAX + 2, "genome-wide\nCpG methylation (%)", True)
    _arrow_panel(axr, te, C_XMAX + 2, "CpG methylation\nat TE loci (%)", False)
    fig.legend(handles=[Line2D([], [], ls="", marker="o", mfc=COL_MINUS, mec="black", mew=0.4, ms=4, label="−dim2"),
                        Line2D([], [], ls="", marker="^", mfc=COL_PLUS, mec="black", mew=0.4, ms=4.5, label="+dim2"),
                        Line2D([], [], color=COL_LINK, lw=0.9, label="WT → mutant")],
               frameon=False, fontsize=FS_XS, loc="lower center", bbox_to_anchor=(0.6, 0.0), ncol=3,
               handlelength=1.2, columnspacing=0.8)
    fig.subplots_adjust(left=0.22, right=0.97, top=0.95, bottom=0.36)


def panel_d(fig):
    if not os.path.exists(src("d")):
        return _missing(fig, "d")
    d = pd.read_csv(src("d"), sep="\t")
    lines = [(s, g) for s, g, _ in LINES if ((d.strain == s) & (d.genotype == g)).any()]
    pos, mids = _line_x(lines)
    ax = fig.add_subplot(111)
    rng = np.random.default_rng(0)
    for (s, g), dd in d.groupby(["strain", "genotype"], sort=False):
        x, st = pos[(s, g)], dd.dim2_status.iloc[0]
        ax.bar(x, dd.delta_mean_meth.mean(), 0.7, color=STATUS_COLORS[st], edgecolor="black", lw=0.4, zorder=2)
        ax.scatter(x + rng.uniform(-0.15, 0.15, len(dd)), dd.delta_mean_meth, s=6, color="black", lw=0, zorder=3)
    ax.axhline(0, color="black", lw=0.6)
    ax.set_xticks([pos[k] for k in lines])
    ax.set_xticklabels([g for _, g in lines], fontsize=FS_S, rotation=90)
    for s, xm in mids.items():
        ax.annotate(style.strain_label(s), xy=(xm, 0), xycoords=("data", "axes fraction"), xytext=(0, -24), textcoords="offset points",
                    ha="center", va="top", fontsize=FS_S)
    ax.set_ylabel("Δ genome-wide CpG methylation\n(evolved − parent, % points)", fontsize=FS_M)
    ax.tick_params(axis="y", labelsize=FS_S)
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=0.24, right=0.98, top=0.88, bottom=0.25)


def panel_e(fig):
    if not os.path.exists(src("e")):
        return _missing(fig, "e")
    d = pd.read_csv(src("e"), sep="\t")
    ax = fig.add_subplot(111)
    x, xs, mids, prev, xt = 0.0, [], {}, None, []
    for r in d.itertuples():
        line = (r.strain, r.genotype)
        if prev is not None and line != prev:
            x += 0.6 if line[0] == prev[0] else 1.0
        xs.append(x)
        mids.setdefault(line, []).append(x)
        prev = line
        x += 1.0
    tot = d[SV_CATS].sum(axis=1).to_numpy()
    bottom = np.zeros(len(d))
    # TE insertions of both callers drawn as one segment (source data keep them separate)
    plot_cats = [("TE insertion", ["TE insertion (pbsv)", "TE insertion (TrEMOLO only)"], style.SV_COLORS["TE insertion (pbsv)"])] + \
                [(c, [c], style.SV_COLORS[c]) for c in SV_CATS if not c.startswith("TE insertion")]
    for lab, cols, colr in plot_cats:
        v = d[cols].sum(axis=1).to_numpy()
        ax.bar(xs, v, 0.8, bottom=bottom, color=colr, edgecolor="white", lw=0.3, zorder=2,
               label=lab)
        bottom += v
    for xx, t in zip(xs, tot):
        ax.text(xx, t + tot.max() * 0.015, str(int(t)), ha="center", va="bottom", fontsize=FS_XS)
    ax.set_xticks(xs)
    ax.set_xticklabels(d.replicate, fontsize=FS_XS)
    for (s, g), xx in mids.items():
        ax.annotate(f"{style.strain_label(s)}\n{g}", xy=(np.mean(xx), 0), xycoords=("data", "axes fraction"), xytext=(0, -9),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_S, linespacing=0.95)
    ax.set_xlim(-0.7, xs[-1] + 0.7)
    ax.set_ylim(0, tot.max() * 1.12)
    ax.set_ylabel("novel SVs per population", fontsize=FS_M)
    ax.tick_params(axis="y", labelsize=FS_S)
    ax.tick_params(axis="x", length=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=FS_S, loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1.0)
    fig.subplots_adjust(left=0.08, right=0.76, top=0.95, bottom=0.24)


def panel_f(fig):
    if not os.path.exists(src("f")):
        return _missing(fig, "f")
    d = pd.read_csv(src("f"), sep="\t")
    ax = fig.add_subplot(111)
    cats = [("shared", "shared"), ("population only", "population"), ("single colony only", "single colony")]
    x, prev, xs, xlab, mids = 0.0, None, [], [], {}
    for r in d.itertuples(index=False):
        if prev is not None and r.line != prev:
            x += 0.7
        xs.append(x)
        note = {"population only": "\n(pop)", "single colony only": "\n(SC)"}.get(r.samples, "")
        xlab.append(f"{r.replicate}{note}")
        mids.setdefault(r.line, []).append(x)
        prev, x = r.line, x + 1.0
    bottom = np.zeros(len(d))
    for col, key in cats:
        v = d[col].to_numpy()
        ax.bar(xs, v, 0.8, bottom=bottom, color=style.POPSC_COLORS[key], edgecolor="white", lw=0.3, zorder=2)
        bottom += v
    for xx, t in zip(xs, bottom):
        ax.text(xx, t + bottom.max() * 0.015, str(int(t)), ha="center", va="bottom", fontsize=FS_XS)
    ax.set_xticks(xs)
    ax.set_xticklabels(xlab, fontsize=FS_XS, linespacing=0.9)
    ax.tick_params(axis="x", length=0)
    for line, xx in mids.items():
        s, g = SC_LINES[line]
        ax.annotate(f"{style.strain_label(s)} {g}", xy=(np.mean(xx), 0), xycoords=("data", "axes fraction"), xytext=(0, -17),
                    textcoords="offset points", ha="center", va="top", fontsize=FS_S)
    ax.set_ylim(0, bottom.max() * 1.4 if bottom.max() else 1)
    ax.set_ylabel("novel TE insertions", fontsize=FS_M)
    ax.tick_params(axis="y", labelsize=FS_S)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(fc=style.POPSC_COLORS[k], label=lab) for lab, k in
                       (("shared (population and SC)", "shared"), ("population only", "population"),
                        ("single colony only", "single colony"))],
              frameon=False, fontsize=FS_S, loc="upper left", ncol=3, handlelength=1.0, columnspacing=1.0)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.95, bottom=0.27)


def panel_g(fig):
    if not os.path.exists(src("g")):
        return _missing(fig, "g")
    d = pd.read_csv(src("g"), sep="\t")
    d = d[d.reads > d.min_reads]                               # read-support filter only, no frequency cut-off
    ax = fig.add_subplot(111)
    grid = np.linspace(0, 100, 501)
    for st, lab, ls in (("pop", "population", "-"), ("SC", "single colony", "--")):
        dd = d[d.sample_type == st]
        v = pd.to_numeric(dd.freq_pct, errors="coerce").dropna().clip(0, 100).to_numpy()
        if len(v) < 3:
            continue
        # KDE with a fixed bandwidth (G_BW_PCT % points), reflected at 0 and 100 %; integrates to 1 over 0-100 %
        refl = np.concatenate([v, -v, 200 - v])
        k = gaussian_kde(refl, bw_method=G_BW_PCT / refl.std(ddof=1))
        y = 3 * k(grid)
        col = style.POPSC_COLORS[lab]
        ax.plot(grid, y, color=col, ls=ls, lw=1.2, label=f"{lab}\n(n = {len(v)})")
        ax.fill_between(grid, y, color=col, alpha=0.25 if st == "pop" else 0.12, lw=0)
        cut = dd.min_freq_pct.iloc[0]
        ax.axvline(cut, color=col, ls=":", lw=0.8)
        ax.text(cut, 0.98, f" {cut:g}%", transform=ax.get_xaxis_transform(), color=col, fontsize=FS_XS,
                va="top", ha="left")
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
    ax.set_xlabel("frequency of the TE call (%)", fontsize=FS_M)
    ax.set_ylabel("density", fontsize=FS_M)
    ax.tick_params(labelsize=FS_S)
    s, g = SC_LINES[G_LINE]
    ax.set_title(f"{style.strain_label(s)} {g}", loc="left", fontsize=FS_S, pad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=FS_S, loc="center left", bbox_to_anchor=(0.55, 0.5), handlelength=1.3, handletextpad=0.5, labelspacing=0.6)
    fig.subplots_adjust(left=0.2, right=0.97, top=0.9, bottom=0.27)


PANELS = {"c": (panel_c, (W_C * MM, ROW_H["c"] * MM)),
          "d": (panel_d, (W_D * MM, ROW_H["de"] * MM)),
          "e": (panel_e, ((PAGE_W - W_D) * MM, ROW_H["de"] * MM)),
          "f": (panel_f, (W_LEFT * MM, ROW_H["fg"] * MM)),
          "g": (panel_g, ((PAGE_W - W_LEFT) * MM, ROW_H["fg"] * MM))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)     # exact size (no tight bbox)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, size = PANELS[p]
    fig = plt.figure(figsize=size)
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_page():
    rest = PAGE_H - TOP_RESERVED_MM - sum(ROW_H.values())
    fig = plt.figure(figsize=(PAGE_W * MM, PAGE_H * MM))
    top, r1, r2, r3, _ = fig.subfigures(5, 1, height_ratios=[TOP_RESERVED_MM, ROW_H["c"], ROW_H["de"], ROW_H["fg"],
                                                             max(rest, 0.01)], hspace=0.0)
    for lab, y in (("a", 0.995), ("b", 0.5)):
        top.text(0.004, y, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left", color="lightgrey")
    sc, _ = r1.subfigures(1, 2, width_ratios=[W_C, PAGE_W - W_C], wspace=0.0)
    sd, se = r2.subfigures(1, 2, width_ratios=[W_D, PAGE_W - W_D], wspace=0.0)
    sf, sg = r3.subfigures(1, 2, width_ratios=[W_LEFT, PAGE_W - W_LEFT], wspace=0.0)
    for sfig, fn, lab in ((sc, panel_c, "c"), (sd, panel_d, "d"), (se, panel_e, "e"), (sf, panel_f, "f"),
                          (sg, panel_g, "g")):
        fn(sfig)
        sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    save(fig, FIG)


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
    draw_page()


if __name__ == "__main__":
    sys.exit(main())
