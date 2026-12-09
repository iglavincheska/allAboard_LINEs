#!/usr/bin/env python3
"""Supplementary Figure 9 — how strongly the genes next to a new insertion / SNP change, by distance from the site.

  a  genes at the new insertions of WT R3 SC2: WT parent -> WT R3 SC2 (carries the insertions)
  b  the same genes: +dim2 parent -> +dim2 R2 SC1 (no insertion)
  c  genes at the new SNPs of +dim2 R2 SC1: +dim2 parent -> +dim2 R2 SC1 (carries the SNPs)
  d  the same genes: WT parent -> WT R3 SC2 (no SNP)
  x = distance of the site from the gene (kb; left = site upstream of the gene start, centre = inside the gene, right =
  downstream of the gene end), y = TPM (log scale); grey dot = parent, circle = evolved line (filled = DESeq2 padj <
  0.05, open = not significant), arrow parent -> evolved (pink = up, teal = down); significant genes labelled by gene
  number. One panel per row (A4 page). Genes = the Fig 4b / c targets (CPM filter, novel DUP / DEL of the carrier dropped); the same x positions
  (incl. the sideways dodge of overlapping genes) in a / b and in c / d. Drawn with Fig4.strength_ax.
Usage:  python SuppFig9.py  |  python SuppFig9.py --source-only
Upstream: RNA_06, GENE_01 (out/GENE).
"""
import os
import sys
import shutil
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style
import Fig4

FIG = "SuppFig10"
IN = Fig4.IN
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data_renumbered", FIG)
OUT = os.path.join(FIGDIR, "output_renumbered")
FILES = ["GENE_targets.tsv", "GENE_all_genes.tsv"]
MM = Fig4.MM
PAGE_W, PAGE_H = 183, 240
YLIM = (-1.15, 4.15)              # log10(TPM + 0.1), the same in every panel
LABEL_GENES = {"b": True, "c": True}   # gene numbers on significant genes (SNP panels too crowded -> Supp Table)
PANELS = [("a", "b", "carrier"), ("b", "b", "other"), ("c", "c", "carrier"), ("d", "c", "other")]


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for f in FILES:
        p = os.path.join(IN, f)
        if os.path.exists(p):
            shutil.copy(p, os.path.join(SRC, f))
        else:
            print("missing", p)


def title(key, in_line):
    s, gt, ot, line, oline, what = Fig4.SETS[key]
    if in_line == "carrier":
        return f"genes at a {what} of {line}: {'WT' if gt == 'WT' else '+dim2'} parent → {line}"
    return f"same genes, no {what.split()[-1]}: {'WT' if ot == 'WT' else '+dim2'} parent → {oline}"


def draw():
    Fig4.SRC = SRC                                         # Fig4.rd reads this figure's source data
    fig = plt.figure(figsize=(PAGE_W * MM, PAGE_H * MM))
    gs = fig.add_gridspec(4, 1, left=0.07, right=0.99, top=0.91, bottom=0.04, hspace=0.62)
    for i, (lab, key, il) in enumerate(PANELS):
        ax = fig.add_subplot(gs[i, 0])
        Fig4.strength_ax(ax, key, il, legend=False, title=False, label_genes=LABEL_GENES[key],
                         ylim=YLIM)
        ax.set_title(title(key, il), loc="left", fontsize=Fig4.FS_S, pad=12)
        ax.text(-0.06, 1.3, lab, transform=ax.transAxes, fontsize=Fig4.FS_PANEL, fontweight="bold", va="top")
    hs = [Line2D([], [], marker="o", ls="", ms=2.5, color="0.55", label="parent"),
          Line2D([], [], marker="o", ls="", ms=3.5, mfc="white", mec="k", mew=0.7, label="evolved, padj ≥ 0.05"),
          Line2D([], [], marker="o", ls="", ms=3.5, mfc=style.COL_MINUS, mec="k", mew=0.3,
                 label="evolved WT R3 SC2, padj < 0.05"),
          Line2D([], [], marker="o", ls="", ms=3.5, mfc=style.COL_PLUS, mec="k", mew=0.3,
                 label="evolved +dim2 R2 SC1, padj < 0.05"),
          Line2D([], [], color=style.sig(6), lw=0.8, label="up"), Line2D([], [], color=style.sig(13), lw=0.8,
                                                                          label="down")]
    fig.legend(handles=hs, loc="upper center", ncol=6, frameon=False, fontsize=Fig4.FS_XS,
               bbox_to_anchor=(0.5, 0.998))
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{FIG}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{FIG}.pdf/.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    if os.path.isdir(IN):
        build_source()
    if not a.source_only:
        draw()


if __name__ == "__main__":
    sys.exit(main())