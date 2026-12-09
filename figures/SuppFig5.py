#!/usr/bin/env python3
"""Supplementary Figure 5 — the transposed fam_1058 LINE (IPO323) aligned with fam_1058 copies of ST99CH_3D7, IR01_26b, IR01_48b

One of the three identical IPO323 WT parent source copies = reference (top: ORF1, ORF2 with the RT and EN domains,
ATG = triangle, stop = bar). Below, full-length copies on the reference coordinates (ST99CH_3D7: the copy with the most
intact ORFs and the copy with the highest identity; IR01_26b, IR01_48b: highest identity), from a mafft alignment (LINE_04):
  upper lane  substitutions vs the reference: synonymous, non-synonymous, premature stop (in the ORF1 / ORF2 frame of
              the reference; ORF2 frame in the overlap), non-coding; dot above = RIP-like (C->T in CpA / G->A in TpG);
              triangles below the line = indels (down = deletion, up = insertion)
  lower lane  the copy's own ATG ORFs (>= 100 aa, sense) with RT / EN hits, ATG and stop
Right: identity to the reference and counts per class (RIP-like % of all substitutions).

Steps:
  1. source data : FINAL/local/out/LINEs/fam1058_strains/* -> figures/source_data_renumbered/SuppFig5/SuppFig5_*.tsv
  2. plots       : figures/output_renumbered/SuppFig5.pdf/.png
Usage:  python SuppFig5_LINE1_schematic.py  |  python SuppFig5_LINE1_schematic.py --source-only
Upstream: LINE_04_fam1058_strain_alignment.py.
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
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style

FIG = "SuppFig5"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
IN = os.path.join(LOCAL_OUT, "LINEs", "fam1058_strains")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", FIG)
OUT = os.path.join(FIGDIR, "output_renumbered")

FS_L, FS_M, FS_S, FS_XS, FS_PANEL = 7, 7, 6, 5, 8
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.labelsize": FS_S, "ytick.labelsize": FS_S, "axes.labelsize": FS_M, "legend.fontsize": FS_S})
MM = 1 / 25.4

PAGE_W, PAGE_H = 183, 92
CLS_COL = {"synonymous": style.sig(14), "non-synonymous": style.sig(3), "premature stop": style.sig(4),
           "non-coding": "#b5b5b5", "codon with indel": "#b5b5b5"}
COL_ORF = "#e9e9e9"
COL_RT, COL_EN = style.sig(11), style.sig(9)
COL_ATG = style.sig(13)
COL_PILOT = style.RNA_GROUP_COLORS["pilot"]
STRAIN_ORDER = ["3D7", "IR0126B", "IR0148B"]
STRAIN_DISPLAY = {"3D7": "ST99CH_3D7", "IR0126B": "IR0126B", "IR0148B": "IR0148B"}

FILES = {"copies": "SuppFig5_copies.tsv", "ref": "SuppFig5_reference_features.tsv", "mut": "SuppFig5_mutations.tsv",
         "indel": "SuppFig5_indels.tsv", "orfs": "SuppFig5_orfs.tsv"}
UPSTREAM = {"copies": "fam1058_strains_copies.tsv", "ref": "fam1058_strains_reference.tsv",
            "mut": "fam1058_strains_mutations.tsv", "indel": "fam1058_strains_indels.tsv",
            "orfs": "fam1058_strains_orfs.tsv"}


def src(k):
    return os.path.join(SRC, FILES[k])


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in UPSTREAM.items():
        p = os.path.join(IN, f)
        if os.path.exists(p):
            df = pd.read_csv(p, sep="\t")
            if k == "copies" and "display" in df.columns:
                df.loc[df['strain'] == '3D7', 'display'] = 'ST99CH_3D7'
            df.to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run LINE_04_fam1058_strain_alignment.py)")
    print(f"Source data -> {SRC}")


def _orf_box(ax, s, e, y, h, col=COL_ORF, ec="black", lw=0.5, z=2):
    ax.add_patch(Rectangle((s, y - h / 2), e - s, h, facecolor=col, edgecolor=ec, lw=lw, zorder=z))


def _atg_stop(ax, s, e, y, h, stop=True):
    ax.plot([s], [y + h / 2 + 0.06], marker="v", ms=3, color=COL_ATG, mew=0, zorder=5, clip_on=False)
    if stop:
        ax.plot([e, e], [y - h / 2 - 0.04, y + h / 2 + 0.04], color="black", lw=1.0, zorder=5)


def _domains(ax, row, y, h):
    for d, col in (("RT", COL_RT), ("EN", COL_EN)):
        a, b = row.get(f"{d}_ref_start"), row.get(f"{d}_ref_end")
        if pd.notna(a) and pd.notna(b):
            _orf_box(ax, a, b, y, h * 0.72, col=col, ec="none", z=3)


def draw():
    need = [k for k in FILES if not os.path.exists(src(k))]
    fig = plt.figure(figsize=(PAGE_W * MM, PAGE_H * MM))
    if need:
        fig.text(0.5, 0.5, f"{', '.join(FILES[k] for k in need)} not found", ha="center", fontsize=FS_S, color="grey")
        return fig
    cp = pd.read_csv(src("copies"), sep="\t")
    rf = pd.read_csv(src("ref"), sep="\t")
    mu = pd.read_csv(src("mut"), sep="\t")
    ind = pd.read_csv(src("indel"), sep="\t")
    orfs = pd.read_csv(src("orfs"), sep="\t")
    ref = cp[cp.rule == "reference"].iloc[0]
    L = int(ref.length)

    ax = fig.add_axes([0.11, 0.14, 0.62, 0.82])
    ax.set_xlim(0, L)
    rows = [r for s in STRAIN_ORDER for _, r in cp[(cp.strain == s) & (cp.rule != "reference")].iterrows()]
    y_ref = len(rows) * 2 - 0.05
    ax.set_ylim(-0.9, y_ref + 0.75)

    # reference annotation: ORF1 / ORF2 on two levels (they overlap), domains, ATG / stop
    lev = {"ORF1": y_ref + 0.32, "ORF2": y_ref - 0.32}
    h = 0.42
    ax.plot([0, L], [y_ref, y_ref], color=COL_PILOT, lw=1.6, solid_capstyle="butt", zorder=1)
    for _, f in rf[rf.feature.isin(["ORF1", "ORF2"])].iterrows():
        y = lev[f.feature]
        _orf_box(ax, f.start, f.end, y, h)
        _atg_stop(ax, f.start, f.end, y, h)
        # label in the longest stretch of the ORF without a domain
        doms = rf[rf.feature.isin(["RT", "EN"]) & (rf.start >= f.start) & (rf.end <= f.end)].sort_values("start")
        edges = [f.start] + [v for _, d in doms.iterrows() for v in (d.start, d.end)] + [f.end]
        gaps = [(edges[i], edges[i + 1]) for i in range(0, len(edges) - 1, 2)]
        g0, g1 = max(gaps, key=lambda g: g[1] - g[0])
        ax.text((g0 + g1) / 2, y, f"{f.feature} ({int(f.aa)} aa)", va="center", ha="center", fontsize=FS_XS, zorder=6)
    for _, f in rf[rf.feature.isin(["RT", "EN"])].iterrows():
        y = lev[f["in"]] if "in" in rf.columns and f["in"] in lev else lev["ORF2"]
        _orf_box(ax, f.start, f.end, y, h * 0.72, col=COL_RT if f.feature == "RT" else COL_EN, ec="none", z=3)
        ax.text((f.start + f.end) / 2, y, f.feature, va="center", ha="center", fontsize=FS_XS, color="white",
                fontweight="bold", zorder=6)
    ax.text(-0.012 * L, y_ref, f"IPO323\n(source copy)", ha="right", va="center", fontsize=FS_S, color=COL_PILOT)

    # copies
    for k, r in enumerate(rows):
        y0 = (len(rows) - 1 - k) * 2 + 0.25              # mutation lane
        y1 = y0 - 0.75                                     # own-ORF lane
        ax.plot([0, L], [y0, y0], color="#7a7a7a", lw=0.6, zorder=1)
        m = mu[mu["copy"] == r["copy"]]
        for cls in ["non-coding", "codon with indel", "synonymous", "non-synonymous", "premature stop"]:
            x = m[m["class"] == cls].ref_pos
            hh = 0.36 if cls == "premature stop" else 0.26
            ax.vlines(x, y0, y0 + hh, color=CLS_COL[cls], lw=0.55, zorder=3 if cls != "premature stop" else 4)
        rip = m[m.RIP_like.astype(str).eq("True")]
        ax.scatter(rip.ref_pos, np.full(len(rip), y0 + 0.44), s=1.3, color="black", lw=0, zorder=4)
        di = ind[ind["copy"] == r["copy"]]
        for _, d in di.iterrows():
            ax.plot([d.ref_pos], [y0 - 0.1], marker="v" if d.type == "deletion" else "^", ms=2.3,
                    color="black" if not d.frameshift else style.sig(4), mew=0, zorder=4)
        ax.plot([0, L], [y1, y1], color="#d0d0d0", lw=0.4, ls=":", zorder=1)
        o = orfs[orfs["copy"] == r["copy"]]
        for _, q in o.iterrows():
            _orf_box(ax, q.ATG_ref_pos, q.end_ref_pos, y1, 0.34)
            _domains(ax, q, y1, 0.34)
            _atg_stop(ax, q.ATG_ref_pos, q.end_ref_pos, y1, 0.34, stop=str(q.has_stop) == "True")
        if not len(o):
            ax.text(L / 2, y1, "no ATG ORF ≥ 100 aa", ha="center", va="center", fontsize=FS_XS, color="#777777")
        name = r.display if isinstance(r.display, str) else STRAIN_DISPLAY.get(r.strain, r.strain)
        name = name.replace(" (", "\n(")
        ax.text(-0.012 * L, y0 - 0.25, f"{name}\n{r.identity:.1f} % id.", ha="right", va="center", fontsize=FS_S)
        ax.text(1.015 * L, y0 - 0.25,
                f"syn {int(r.n_synonymous)} · non-syn {int(r.n_non_synonymous)} · stop {int(r.n_premature_stop)}\n"
                f"non-coding {int(r.n_non_coding)} · indels {int(r.n_indels)} ({int(r.n_frameshifts)} frameshift)\n"
                f"RIP-like {int(r.n_RIP_like)} / {int(r.substitutions)} ({r.pct_RIP_like:.0f} %)",
                ha="left", va="center", fontsize=FS_XS, clip_on=False)
    ax.set_yticks([])
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.set_xlabel("position in the IPO323 source copy (bp)")

    hd = [Patch(color=CLS_COL["synonymous"], label="synonymous"),
          Patch(color=CLS_COL["non-synonymous"], label="non-synonymous"),
          Patch(color=CLS_COL["premature stop"], label="premature stop"),
          Patch(color=CLS_COL["non-coding"], label="non-coding"),
          Line2D([], [], ls="", marker="o", ms=2, color="black", label="RIP-like (CpA / TpG)"),
          Line2D([], [], ls="", marker="v", ms=3, color="black", label="deletion / insertion"),
          Patch(facecolor=COL_ORF, edgecolor="black", lw=0.5, label="ATG ORF"),
          Patch(color=COL_RT, label="RT"), Patch(color=COL_EN, label="EN"),
          Line2D([], [], ls="", marker="v", ms=3, color=COL_ATG, label="ATG"),
          Line2D([], [], ls="", marker="|", ms=5, mew=1, color="black", label="stop")]
    fig.legend(handles=hd, loc="lower center", ncol=11, frameon=False, fontsize=FS_XS, handlelength=1.0,
               columnspacing=0.8, handletextpad=0.3, bbox_to_anchor=(0.5, 0.0))
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    if os.path.isdir(LOCAL_OUT):
        build_source()
    if a.source_only:
        return
    fig = draw()
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{FIG}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{FIG}.pdf/.png")


if __name__ == "__main__":
    sys.exit(main())
