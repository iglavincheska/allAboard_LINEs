#!/usr/bin/env python3
"""Supplementary Figure 6 — how well the pilot and passenger copies can be quantified, and their expression
and CpG methylation in IPO323 WT vs +dim2

  a  mappability of every pilot, passenger and other-TE copy: % of the 150-mers of the copy that occur once in the
     genome (CHIP_01, k = MAP_K). The intact fam_1058 copies (ORF1 + ORF2, Supp Table 5) are marked: three of them
     are identical to each other, so almost none of their k-mers are unique and reads from them cannot be assigned
     to one copy. The family as a whole is mappable (median MAP_MED), so the pilot is quantified at family level
     and the passengers copy by copy. WT-expressed pilot and passenger copies (>= 1 CPM in >= 2/3 replicates)
     are shown in their group colors, non-expressed copies in grey, and the 5 intact copies as open diamonds
  b  copies detected as expressed per group, WT and +dim2: max = all alignments (TElocal, multimapping reads
     distributed), min = uniquely mapped reads only, and the >= B_CPM CPM set used everywhere else (>= 1 CPM in
     >= 2/3 replicates). The min-max range is the uncertainty left by the near-identical copies of panel a
  c  expression of the expressed genes (A_GENE_FILTER; >= 1 CPM in >= 2/3 replicates in either genotype)
     (histogram of TPM, log scale; mean of 3 replicates), IPO323 WT (left) and +dim2 (right). Markers: the
     family-level TEcount TPM of the pilot and of the passengers (quantified per family, which does not depend
     on how multimapping reads are split) and the same total divided by the WT expressed-copy count in both
     genotypes, with the percentile of the gene distribution each falls in. Per-copy TPM is not shown
     (--extra tpm_pilot / tpm_passenger / tpm_other)
  (the former panel d, TPM summed over the expressed copies per group with the TEcount DESeq2 result, is Fig 2f;
   still drawn as --extra group_TPM)
  d  CpG methylation (5mC %, per copy) in WT and +dim2 of EVERY pilot and passenger copy with 5mC data and of an
     other-TE control matched to them on copy length and CpG density (E_ALL_COPIES; the other TEs are much
     shorter on average, so an unmatched control is confounded). Copies under E5_MIN_LEN bp are left out: they
     carry few CpG sites, so their methylation is noisy and they hardly gain methylation in +dim2 (median +1 point
     below 500 bp, +47 above). Copies detected as expressed (>= 1 CPM in >= 2/3 replicates in either genotype) are
     drawn in the group colour, the rest in grey. Paired Wilcoxon signed-rank test per group (WT vs +dim2)
Expressed = >= 1 CPM in >= 2/3 replicates in either genotype (TElocal), with a log2FC and a Δ5mC (Fig 2g-i).
TPM: per copy from TElocal counts / copy length (panels a, b, d); per family from TEcount counts / mean copy
length of the family (panel c, RNA_05). Genes are scaled with the same run as the TE features they are shown with.
Extra panels (separate files only, not on the page; EXTRAS): tpm_pilot / tpm_passenger / tpm_other = TPM per
expressed copy, WT vs +dim2 (the earlier panels b-d); read_mappability = % uniquely mapped read pairs per expressed
copy; profile = Fig 2f for the 5 intact copies with the unique-read coverage; passenger waterfall +dim2/WT;
passenger log2FC by methylation gain; 5mC_density = density of the methylation change of the passenger copies split
by expression -> output/SuppFig5_extra_<name>.pdf/.png

Steps:
  1. source data : FINAL/local/out/{RNA,CHIP,TE}/* -> figures/source_data_renumbered/SuppFig6/SuppFig5<panel>_*.tsv
  2. plots       : panels -> figures/output_renumbered/SuppFig6<panel>.pdf/.png and the page -> SuppFig5.pdf/.png
Usage:  python SuppFig6.py  |  python SuppFig6.py --panel c  |  python SuppFig6.py --extra 5mC_density
Upstream: RNA_01_deseq2_IPO323.R, RNA_02_TE_expression_IPO323.py, RNA_03_TPM_IPO323.py,
CHIP_01_mappability.py (a), LINE_03_fam1058_engines_parents.py (a: intact copies), 5mC_02_parent_TE_copies.py (d);
extra profile: RNA_02 -> LINE_05_fam1058_expressed_alignment.py -> RNA_02 again.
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

FIG = "SuppFig6"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
RNA = os.path.join(LOCAL_OUT, "RNA")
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
ROW_H = {"abc": 96, "de": 58}                 # page: row 1 = (a over b) | c, row 2 = d | e
W_AB = 70                                     # a and b, stacked in one column (c = the rest of the row)
H_A = 0.5                                     # share of row 1 taken by a (b takes the rest)
W_D, W_E = 62, 80                             # d, e (the rest of their row stays empty)
C_STACK = True                                # c: WT over +dim2 (False = side by side)
D_EXPRESSED = "expressed_cpm"                 # d: which copies are counted -- "expressed_cpm" (>= 1 CPM in
#                                               >= 2/3 replicates of either genotype, as in b and c) or "fh_set"
#                                               (the copies with a log2FC and a 5mC change, i.e. the Fig 2g-i set)
D_GROUPS = ("pilot", "passenger")             # d: one pair of bars per group
D_PSEUDO = 0.01                               # d: floor of the log axis for a group with 0 TPM
C_PER_COPY = "expressed_WT"                   # c: divide both genotype totals by the WT expressed-copy count;
#                                               "expressed" uses that genotype's count; "all" uses every copy
MAP_K = 150                                   # a: k-mer length of the mappability track (CHIP_01)
MAP_GROUPS = ("pilot", "passenger", "other TEs")
MAP_LOW = 50                                  # a: "poorly mappable" cut-off quoted in the panel (% unique k-mers)
A_EXPR_MIN_CPM, A_EXPR_MIN_REPS = 1, 2        # a: WT-expressed copies marked in addition to intact copies
B_GROUPS = ("pilot", "passenger")             # b
B_CPM = 1                                     # b: CPM cut-off of the set used elsewhere (label only)
B_GAP = 0.66                                  # b: x distance between the groups
A_WIDTH = (5, 95)                             # a: thin line = these percentiles; thick line = IQR
A_GENE_FILTER = "cpm"                         # a: "cpm" = only expressed genes, same rule as the TE copies (>= 1 CPM
                                              # in >= 2/3 replicates in either genotype; RNA_03 expressed_cpm);
                                              # "none" = all genes with TPM > 0
A_GROUPS = ("passenger", "pilot")             # c: marker rows, bottom to top
B_PSEUDO = 0.01                               # extra tpm_*: TPM pseudocount for the log axis
B_SHARE_Y = True                              # extra tpm_*: same y range in the three panels
COL_RAND = "#9a9a9a"

E_ALL_COPIES = True        # e: all pilot / passenger copies with 5mC data + a matched other-TE control
#                            (False = only the expressed copies of b-d, as before)
E5_MIN_LEN = 500           # e: shortest copy kept (bp); 0 = no filter (every copy with 5mC data). Copies below
#                            ~500 bp carry few CpG sites, so their mean methylation is noisy (a few IPO323 WT
#                            fragments reach > 40 % 5mC) and they hardly gain methylation in +dim2 (median +1 point
#                            below 500 bp, +47 above) — set this to 500 to leave them out
E5_LEN_SCALE = 0.3         # e (matched control): nearest other-TE copy without replacement, distance =
E5_CPG_SCALE = 0.10        # ((dlog10 length)/E5_LEN_SCALE)^2 + ((dlog10 CpG density)/E5_CPG_SCALE)^2
E5_GROUPS = [("pilot", "pilot", "COL_PILOT"), ("passenger", "passenger", "COL_PASS"),
             ("other TEs (matched)", "other TEs\n(matched)", "COL_RAND")]
E5_COL_SILENT = "#d9d9d9"  # e: copies not detected as expressed (lines and dots); expressed = the group colour
D5_BW = 0.25               # extra 5mC_density: KDE bandwidth (scipy gaussian_kde bw_method)
D5_XLIM = (-20, 90)        # extra 5mC_density: x range (percentage points)
D5_ROW = 1.0               # extra 5mC_density: vertical spacing of the ridgeline rows
GAIN_PP = 10
C_SORT_BY = "ratio"                           # c: sort the bars by "ratio", "TPM_dim2_mean" or "TPM_WT_mean"
C_PSEUDO = 0.01                               # c: TPM pseudocount in log2(+dim2 / WT)
COL_WT, COL_DIM2 = style.COL_MINUS, style.COL_PLUS
COL_PILOT, COL_PASS = style.RNA_GROUP_COLORS["pilot"], style.RNA_GROUP_COLORS["passenger"]
COL_GAIN = style.sig(5)                       # passengers with a methylation gain > GAIN_PP
A_BINS = 60
C_LAB = {"expressed": " expressed", "expressed_WT": " expressed in WT", "all": ""}
W = [f"IPO323_WT_parent_R{i}" for i in (1, 2, 3)]
D = [f"IPO323_dim2_parent_R{i}" for i in (1, 2, 3)]

FILES = {"map": "SuppFig5a_kmer_mappability.tsv", "exp": "SuppFig5b_expressed_copies.tsv",
         "tpm": "SuppFig5c_TEcount_TPM.tsv", "gtpm": "SuppFig5c_group_TPM.tsv",
         "ctpm": "SuppFig5d_TPM_copies.tsv", "te": "SuppFig5d_TEcount_deseq2.tsv", "all5mC": "SuppFig5e_all_copies_5mC.tsv", "copies": "SuppFig5_extra_copies_TPM_5mC.tsv",
         "split": "SuppFig5_extra_passenger_split.tsv", "summary": "SuppFig5_extra_passenger_split_summary.tsv",
         "rmap": "SuppFig5_extra_read_mappability.tsv",
         "prof": "SuppFig5_extra_profile_bins_fullORF.tsv", "prof_reg": "SuppFig5_extra_profile_regions_fullORF.tsv"}
ENGINES = os.path.join(LOCAL_OUT, "TE", "fam1058_parents", "fam1058_engines_copies.tsv")
ENGINE_GENOME = "IPO323 WT parent"            # a: genome column of ENGINES
GROUPS = [("pilot", "pilot", COL_PILOT), ("passenger", "passenger", COL_PASS),
          ("other TEs (random)", "other TEs\n(random)", COL_RAND)]


def src(k):
    return os.path.join(SRC, FILES[k])


def build_source():
    os.makedirs(SRC, exist_ok=True)
    for k, f in (("tpm", "IPO323_TEcount_TPM.tsv"), ("copies", "IPO323_expressed_copies_TPM_5mC.tsv"), ("split", "IPO323_passenger_methylation_split.tsv"),
                 ("summary", "IPO323_passenger_split_summary.tsv"), ("rmap", "IPO323_copy_mappability.tsv"),
                 ("exp", "IPO323_expressed_copies_per_family.tsv")):
        p = os.path.join(RNA, f)
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t")
            d.to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run RNA_03 / RNA_05)")
    # a: k-mer mappability of every TE copy (CHIP_01) + the intact fam_1058 copies of LINE_03 (matched by overlap)
    km = os.path.join(LOCAL_OUT, "CHIP", f"kmer_mappability_IPO323_WT_parent_k{MAP_K}.tsv")
    if os.path.exists(km):
        m = pd.read_csv(km, sep="\t", dtype={"family": str})
        m = m[(m["type"] == "TE") & m.group.isin(MAP_GROUPS)].copy()
        m["intact"] = False
        expr_path = os.path.join(RNA, "IPO323_TE_copies_expression.tsv")
        if os.path.exists(expr_path):
            e = pd.read_csv(expr_path, sep="\t")
            wt_cpm = [f"cpm_WT_R{i}" for i in (1, 2, 3)]
            expressed_wt = e.loc[
                e[wt_cpm].ge(A_EXPR_MIN_CPM).sum(axis=1).ge(A_EXPR_MIN_REPS), "copy"
            ]
            m["expressed_WT"] = m["copy"].isin(expressed_wt)
        else:
            m["expressed_WT"] = False
            print(f"  WARNING: {expr_path} not found -> panel a WT-expressed copies not marked")
        if os.path.exists(ENGINES):
            e = pd.read_csv(ENGINES, sep="\t")
            e = e[(e.genome == ENGINE_GENOME) & e.ORF1_ORF2_intact.astype(str).eq("True")]
            loc = e["copy"].str.extract(r"^(.+):(\d+)-(\d+)")
            for ch, a_, b_ in zip(loc[0], loc[1].astype(int), loc[2].astype(int)):
                ov = (m.end.clip(upper=b_) - m.start.clip(lower=a_)).clip(lower=0) * (m.chrom == ch)
                if ov.max() > 0:
                    m.loc[ov.idxmax(), "intact"] = True
        else:
            print(f"  WARNING: {ENGINES} not found (run LINE_03) -> a: intact copies not marked")
        m[["chrom", "start", "end", "copy", "family", "group", "length", "pct_unique_kmer", "intact",
           "expressed_WT"]].to_csv(src("map"), sep="\t", index=False, float_format="%.4g")
    else:
        print(f"  WARNING: {km} not found (run CHIP_01_mappability.py) -> {FILES['map']} not rebuilt")
    # c: family-level TEcount TPM (RNA_05) summed per group, per replicate.  Quantified at family level because
    #    TElocal truncates copy counts, so summing them loses the fractional assignment of reads shared by
    #    near-identical copies; "copies" stays the number of annotated copies of the group.
    ftp = os.path.join(RNA, "IPO323_TEcount_TPM.tsv")
    if os.path.exists(ftp):
        x = pd.read_csv(ftp, sep="\t")
        x = x[x["type"] == "TE"]
        cols = ["TPM_" + c for c in W + D]
        g = x.groupby("group")[cols].sum()
        g.insert(0, "copies", x.groupby("group").copies.sum().astype(int))
        g.reset_index().to_csv(src("gtpm"), sep="\t", index=False, float_format="%.6g")
    else:
        print(f"  WARNING: {ftp} not found (run RNA_05_TEcount_TPM_IPO323.py) -> panel c markers not rebuilt")
    # d: per-copy TPM of every TE copy, with its family and group (summed per family in the panel)
    tp = os.path.join(RNA, "IPO323_TPM_features.tsv")          # per-copy TElocal TPM (RNA_03)
    if os.path.exists(tp):
        x = pd.read_csv(tp, sep="\t")
        x = x[x["type"] != "gene"].copy()
        x["fam"] = x.feature.str.extract(r"FAMILY[_-](\d+)")[0]
        x[["feature", "copy", "group", "fam", "length", "fh_set", "expressed_cpm"]
          + ["TPM_" + c for c in W + D]].to_csv(src("ctpm"), sep="\t", index=False, float_format="%.6g")
    te_ = os.path.join(RNA, "deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv")   # d: family-level DESeq2 (RNA_07)
    if os.path.exists(te_):
        x = pd.read_csv(te_, sep="\t")
        x = x[(x.type == "TE") & x.run.isin(["grouped", "family"])]
        x[["run", "feature", "baseMean", "log2FC_shrunk", "padj"]].to_csv(src("te"), sep="\t", index=False,
                                                                          float_format="%.6g")
    else:
        print(f"  WARNING: {te_} not found (run RNA_07) -> {FILES['te']} not rebuilt")
    for k, p in (("prof", os.path.join(RNA, "IPO323_1058_profile_bins_fullORF.tsv")),
                 ("prof_reg", os.path.join(RNA, "IPO323_1058_profile_regions_fullORF.tsv"))):
        if os.path.exists(p):
            pd.read_csv(p, sep="\t").to_csv(src(k), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run RNA_02 -> LINE_05 -> RNA_02)")
    # e: 5mC of EVERY pilot / passenger copy + an other-TE control matched on length and CpG density
    #    (the other TEs are much shorter on average, so an unmatched control is confounded)
    f5 = os.path.join(LOCAL_OUT, "5mC_parent_TE_per_copy.tsv")
    if os.path.exists(f5):
        d = pd.read_csv(f5, sep="\t", dtype={"family": str})
        d = d[(d.strain == "IPO323") & d.delta_mut_wt.notna() & (d.len_bp >= E5_MIN_LEN)].copy()
        # CpG sites per bp of the measured part of the copy: the quantity the panel's values are a mean over
        d["cpg_density"] = d.n_cpg_plus / d.len_noCDS_bp.replace(0, np.nan)
        d = d[d.cpg_density.gt(0)].copy()
        d["fam"] = d.family.astype(str).str.extract(r"(\d+)$")[0]
        d["group"] = np.where(d.fam.eq("1058"), "pilot",
                              np.where(d.fam.isin(["148", "164", "1222"]), "passenger", "other TEs"))
        tgt = d[d.group != "other TEs"]
        pool = d[d.group == "other TEs"].reset_index(drop=True)
        pl, pk = np.log10(pool.len_bp.to_numpy(float)), np.log10(pool.cpg_density.to_numpy(float))
        used, sel = np.zeros(len(pool), bool), []
        for _, r in tgt.sort_values("len_bp", ascending=False).iterrows():    # longest first: hardest to match
            dist = ((pl - np.log10(r.len_bp)) / E5_LEN_SCALE) ** 2 \
                + ((pk - np.log10(r.cpg_density)) / E5_CPG_SCALE) ** 2
            dist[used] = np.inf
            i = int(np.argmin(dist))
            if np.isfinite(dist[i]):
                used[i] = True
                sel.append(i)
        m = pool.iloc[sel].copy()
        m["group"] = "other TEs (matched)"
        keep = ["chrom", "start", "end", "family", "fam", "order", "kimura80", "cpg_density", "len_bp",
                "meth_wt", "meth_mut", "delta_mut_wt", "group"]
        out = pd.concat([tgt, m])[keep].rename(columns={"meth_wt": "meth_WT", "meth_mut": "meth_dim2",
                                                        "delta_mut_wt": "delta5mC"})
        # transcriptionally active? (>= 1 CPM in >= 2/3 replicates in either genotype; RNA_02 per-copy table.
        # The 5mC table is 0-based, the expression table 1-based: start + 1)
        ex = os.path.join(RNA, "IPO323_TE_copies_expression.tsv")
        out["expressed"] = False
        if os.path.exists(ex):
            t = pd.read_csv(ex, sep="\t", dtype={"family": str})
            cw = [f"cpm_WT_R{i}" for i in (1, 2, 3)]
            cd = [f"cpm_+dim2_R{i}" for i in (1, 2, 3)]
            t["expr"] = ((t[cw] >= 1).sum(axis=1) >= 2) | ((t[cd] >= 1).sum(axis=1) >= 2)
            key = dict(zip(t.Chr.astype(str) + ":" + t.Start.astype(str) + "-" + t.End.astype(str), t.expr))
            out["expressed"] = (out.chrom.astype(str) + ":" + (out.start + 1).astype(str) + "-"
                                + out.end.astype(str)).map(key).fillna(False)
        else:
            print(f"  WARNING: {ex} not found -> e: expressed copies not marked")
        out.to_csv(src("all5mC"), sep="\t", index=False, float_format="%.5g")
    else:
        print(f"  WARNING: {f5} not found (run 5mC_02_parent_TE_copies.py) -> {FILES['all5mC']} not rebuilt")
    print(f"Source data -> {SRC}")


def _gain(s):
    """gain flag and cut-off label from the source (RNA_03: Gaussian mixture or fixed); fallback GAIN_PP."""
    if "gain" in s.columns:
        g = s["gain"].astype(str).eq("True")
        thr = float(s.gain_threshold_pp.iloc[0]) if "gain_threshold_pp" in s.columns and len(s) else GAIN_PP
    else:
        g, thr = s.delta5mC > GAIN_PP, GAIN_PP
    return g.to_numpy(), thr


def _missing(fig, k):
    fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def _ordinal(n):
    n = int(round(n))
    return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"


def _short(copy):
    p = str(copy).split("_")
    try:
        return f"chr{p[-4]}:{int(p[-2]) / 1e6:.2f} Mb"
    except (IndexError, ValueError):
        return str(copy)


def panel_a(fig):
    """% of the 150-mers (MAP_K) of each copy that occur once in the genome, per group; pilot/passenger copies
    expressed in WT are group-colored, non-expressed copies are grey, and intact fam_1058 copies are diamonds."""
    if not os.path.exists(src("map")):
        return _missing(fig, "map")
    m = pd.read_csv(src("map"), sep="\t", dtype={"family": str})
    if "expressed_WT" not in m.columns:
        raise ValueError(f"{src('map')} lacks expressed_WT; regenerate source data with --source-only")
    m["intact"] = m.intact.astype(str).str.lower() == "true"
    m["expressed_WT"] = m.expressed_WT.astype(str).str.lower() == "true"
    ax = fig.add_axes([0.21, 0.25, 0.75, 0.53])
    rng = np.random.default_rng(6)
    cols = {"pilot": COL_PILOT, "passenger": COL_PASS, "other TEs": COL_RAND}
    for i, grp in enumerate(MAP_GROUPS):
        x = m[m.group == grp]
        v = x.pct_unique_kmer.to_numpy(float)
        if not len(v):
            continue
        c = cols[grp]
        ax.boxplot(v, positions=[i], widths=0.5, showfliers=False, patch_artist=True, zorder=2,
                   boxprops={"facecolor": c, "alpha": 0.35, "lw": 0.5}, medianprops={"color": "black", "lw": 0.9},
                   whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        jit = rng.uniform(-0.17, 0.17, len(v))
        if grp in ("pilot", "passenger"):
            expressed = x.expressed_WT.to_numpy()
            ax.scatter(i + jit[~expressed], v[~expressed], s=2.5, color="#bdbdbd", lw=0, alpha=0.5, zorder=3)
            ax.scatter(i + jit[expressed], v[expressed], s=2.5, color=c, lw=0, alpha=0.85, zorder=3)
        else:
            ax.scatter(i + jit, v, s=2.5, color=c, lw=0, alpha=0.5, zorder=3)
        it = x.intact.to_numpy()
        if it.any():                                     # the intact copies on top, as open diamonds
            ax.scatter(i + jit[it], v[it], s=16, marker="D", facecolor="none", edgecolor="black", lw=0.6, zorder=4)
        ax.text(i, 1.0, f"n = {len(v)}\nmedian {np.median(v):.0f}%\n{(v < MAP_LOW).mean() * 100:.0f}% < {MAP_LOW}%",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS, color=c)
    ax.set_xticks(range(len(MAP_GROUPS)), [g.replace(" ", "\n") for g in MAP_GROUPS], fontsize=FS_S)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(MAP_GROUPS) - 0.4)
    ax.set_ylim(-3, 103)
    ax.set_ylabel(f"unique {MAP_K}-mers (% of the copy)")
    ax.spines[["top", "right"]].set_visible(False)
    n_i = int(m.intact.sum())
    ax.legend(handles=[
        Line2D([], [], marker="o", ls="none", mfc=COL_PILOT, mec=COL_PILOT, ms=3.2,
               label="WT-expressed pilot"),
        Line2D([], [], marker="o", ls="none", mfc=COL_PASS, mec=COL_PASS, ms=3.2,
               label="WT-expressed passenger"),
        Line2D([], [], marker="o", ls="none", mfc="#bdbdbd", mec="#bdbdbd", ms=3.2,
               label="not WT-expressed"),
        Line2D([], [], marker="D", ls="none", mfc="none", mec="black", mew=0.6, ms=3.2,
               label=f"intact ORF1 + ORF2 (n = {n_i})")
    ], loc="upper center", ncol=2, frameon=False, fontsize=FS_XS, handletextpad=0.3, columnspacing=0.8,
       bbox_to_anchor=(0.5, -0.17))


def panel_b(fig):
    """copies detected as expressed per group and genotype: max (all alignments), min (uniquely mapped reads) and
    the >= B_CPM CPM set; the open bar is every copy of the group."""
    if not os.path.exists(src("exp")):
        return _missing(fig, "exp")
    d = pd.read_csv(src("exp"), sep="\t", dtype={"family": str})
    d = d[d.level == "group"] if "level" in d.columns else d
    cpm_col = next(c for c in d.columns if c.startswith("cpm") and c.endswith("_expressed"))
    layers = [("max_expressed", 0.3, "max (all alignments)"), ("min_expressed", 0.6, "min (unique reads)"),
              (cpm_col, 1.0, f"≥ {B_CPM} CPM set (in min)")]
    w = 0.26
    ax = fig.add_axes([0.17, 0.2, 0.8, 0.55])
    ymax = d.loc[d.family.isin(B_GROUPS), "copies"].max() * 1.06
    for k, grp in enumerate(B_GROUPS):
        col = style.RNA_GROUP_COLORS[grp]
        for j0, g in enumerate(["WT", "+dim2"]):
            j = k * B_GAP + (j0 - 0.5) * (w + 0.07)
            r = d[(d.family == grp) & (d.genotype == g)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.bar(j, r.copies, w, facecolor="none", edgecolor=col, lw=0.7)
            for c_, a_, _ in layers:
                ax.bar(j, r[c_], w, color=col, alpha=a_, lw=0)
            vals = sorted([(r.copies, f"{int(r.copies)}")] + [(r[c_], f"{int(r[c_])}") for c_, _, _ in layers])
            ys, gap = [], 0.065 * ymax                   # numbers right of the bar, pushed apart where close
            for v, _ in vals:
                ys.append(max(v, ys[-1] + gap) if ys else v)
            for (v, t), y in zip(vals, ys):
                ax.text(j + w / 2 + 0.02, y, t, ha="left", va="center", fontsize=FS_XS)
            ax.text(j, -0.02 * ymax, g, ha="center", va="top", fontsize=FS_XS, color=COL_WT if g == "WT" else COL_DIM2)
    ax.set_xticks([k * B_GAP for k in range(len(B_GROUPS))],
                  [g + "s" if g == "passenger" else g for g in B_GROUPS])
    ax.tick_params(axis="x", length=0, pad=8)
    ax.set_xlim(-0.35, (len(B_GROUPS) - 1) * B_GAP + 0.35)
    ax.set_ylim(0, ymax)
    ax.set_ylabel("copies")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(facecolor="none", edgecolor="grey", lw=0.7, label="all copies")] +
                      [Patch(color="grey", alpha=a_, label=lab) for _, a_, lab in layers],
              loc="upper center", ncol=2, frameon=False, fontsize=FS_XS, handlelength=0.9, columnspacing=0.8,
              bbox_to_anchor=(0.5, 1.22))


def panel_c(fig):
    """gene TPM histograms (WT, +dim2) with, per group, the family-level TEcount TPM and that total
    divided by the number of copies expressed in WT, each with the percentile of the gene distribution it falls in."""
    if not os.path.exists(src("tpm")):
        return _missing(fig, "tpm")
    d = pd.read_csv(src("tpm"), sep="\t")
    ok = d.fh_set.astype(str).eq("True") if "fh_set" in d.columns else True
    genes = d[d["type"] == "gene"]
    n_all = len(genes)
    if A_GENE_FILTER == "cpm" and "expressed_cpm" in d.columns:
        genes = genes[genes.expressed_cpm.astype(str).eq("True")]
        flt = f"of {n_all} genes, expressed\n(≥ 1 CPM in ≥ 2/3 replicates)"
    else:
        if A_GENE_FILTER == "cpm":
            print("  NOTE: no expressed_cpm column (rerun RNA_03_TPM_IPO323.py); panel a shows all genes")
        flt = "genes with TPM > 0"
    allv = pd.concat([genes.TPM_WT_mean, genes.TPM_dim2_mean])
    lo = max(allv[allv > 0].min(), 1e-3)
    hi = max(allv.max(), d.loc[d["type"] == "TE", ["TPM_WT_mean", "TPM_dim2_mean"]].max().max())
    bins = np.logspace(np.log10(lo), np.log10(hi), A_BINS)
    gt = pd.read_csv(src("gtpm"), sep="\t") if os.path.exists(src("gtpm")) else None
    ne = {}                                   # expressed copies per group and genotype (the >= 1 CPM set of panel b)
    if os.path.exists(src("exp")):
        e_ = pd.read_csv(src("exp"), sep="\t", dtype={"family": str})
        e_ = e_[e_.level == "group"] if "level" in e_.columns else e_
        cc = next(c for c in e_.columns if c.startswith("cpm") and c.endswith("_expressed"))
        ne = {(r.family, r.genotype): int(r[cc]) for _, r in e_.iterrows()}
    for j, (mean, lab, reps, geno) in enumerate((("TPM_WT_mean", "IPO323 WT", W, "WT"),
                                                 ("TPM_dim2_mean", "IPO323 +dim2", D, "+dim2"))):
        ax = fig.add_axes([0.15, 0.56 - j * 0.46, 0.8, 0.26] if C_STACK
                          else [0.09 + j * 0.47, 0.17, 0.38, 0.52])
        g = genes[mean]
        n0 = int((g <= 0).sum())
        g = g[g > 0]
        ax.hist(g, bins=bins, color="#c9c9c9", lw=0)
        ax.set_xscale("log")
        ymax = ax.get_ylim()[1]
        for i, grp in enumerate(A_GROUPS):
            col = style.RNA_GROUP_COLORS[grp]
            if gt is None or grp not in set(gt.group):
                continue
            r = gt[gt.group == grp].iloc[0]
            tot = float(r[["TPM_" + c for c in reps]].mean())    # family level: sum over copies, mean of replicates
            n_ex = int(r.copies) if C_PER_COPY == "all" else \
                ne.get((grp, "WT" if C_PER_COPY == "expressed_WT" else geno))
            if not n_ex:
                continue
            per = tot / n_ex
            y = ymax * (1.03 + 0.08 * i)
            for v, mk in ((tot, "v"), (per, "o")):
                vv = min(max(v, bins[0]), bins[-1])
                ax.plot([vv], [y], marker=mk, ms=3 if mk == "o" else 3.6, color=col, clip_on=False, zorder=4)
                ax.plot([vv, vv], [0, y], color=col, lw=0.5, ls=(0, (2, 2)), clip_on=False, zorder=1, alpha=0.8)
        ax.set_ylim(0, ymax)
        ax.set_xlim(bins[0], bins[-1])
        ax.set_xlabel(f"expression in {lab} (TPM)")
        ax.set_ylabel("genes")
        ax.text(0.98, 0.45, f"{len(g)} {flt}" + (f"\n(+ {n0} with 0 TPM)" if n0 else "") +
                f"\nmedian {g.median():.2g} TPM",
                transform=ax.transAxes, ha="right", va="top", fontsize=FS_XS, color="#555555")
        ax.text(0.5, 1.3 if C_STACK else 1.26, lab, transform=ax.transAxes, fontsize=FS_S, fontweight="bold",
                ha="center", va="top")
        ax.spines[["top", "right"]].set_visible(False)
    # Add pilot/passenger legend
    fig.legend(handles=[Patch(facecolor=style.RNA_GROUP_COLORS["pilot"], label="pilot"),
                        Patch(facecolor=style.RNA_GROUP_COLORS["passenger"], label="passenger")],
               loc="center", ncol=2, frameon=False, fontsize=FS_XS,
               bbox_to_anchor=(0.5, -0.08))


def _copies():
    return pd.read_csv(src("copies"), sep="\t") if os.path.exists(src("copies")) else None


def _paired(ax, a, b, col, ylog):
    """paired WT / +dim2 values per copy: lines + dots + boxes; returns (n lower, n, paired Wilcoxon P)."""
    rng = np.random.default_rng(7)
    jit = rng.uniform(-0.07, 0.07, len(a))
    alpha = 0.6 if len(a) <= 20 else 0.18
    for x0, x1, y0, y1 in zip(jit, 1 + jit, a, b):
        ax.plot([x0, x1], [y0, y1], color=col, lw=0.4, alpha=alpha, zorder=1)
    for i, (v, c) in enumerate(((a, COL_WT), (b, COL_DIM2))):
        ax.boxplot(v, positions=[i], widths=0.45, showfliers=False, patch_artist=True, zorder=2,
                   boxprops={"facecolor": "none", "lw": 0.6}, medianprops={"color": "black", "lw": 1.0},
                   whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        ax.scatter(i + jit, v, s=5 if len(a) <= 20 else 3, color=c, lw=0.2, edgecolor="black", zorder=3)
    if ylog:
        ax.set_yscale("log")
    ax.set_xticks([0, 1], ["WT", "+dim2"])
    ax.set_xlim(-0.5, 1.5)
    ax.spines[["top", "right"]].set_visible(False)


def _ptxt(p):
    return "n.s." if not np.isfinite(p) else (f"P = {p:.2g}" if p >= 1e-3 else f"P = {p:.1e}")


def _tpm_panel(fig, grp, title):
    c = _copies()
    if c is None:
        return _missing(fig, "copies")
    x = c[c.group == grp]
    ax = fig.add_axes([0.3, 0.17, 0.66, 0.64])
    col = dict((g, k) for g, _, k in GROUPS)[grp]
    a, b = x.TPM_WT_mean.to_numpy(), x.TPM_dim2_mean.to_numpy()
    _paired(ax, a + B_PSEUDO, b + B_PSEUDO, col, ylog=True)
    if B_SHARE_Y:
        v = np.r_[c.TPM_WT_mean, c.TPM_dim2_mean] + B_PSEUDO
        ax.set_ylim(v.min() / 1.6, v.max() * 1.6)
    P = stats.wilcoxon(a, b).pvalue if len(a) > 1 else np.nan
    fc = np.median(np.log2((b + B_PSEUDO) / (a + B_PSEUDO)))
    ax.text(0.5, 1.0, f"{int((b < a).sum())}/{len(a)} lower in +dim2\nmedian log2FC {fc:+.2f}\n{_ptxt(P)}",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=FS_XS)
    ax.set_ylabel(f"TPM (+ {B_PSEUDO:g})")
    ax.set_title(f"{title} (n = {len(a)})", fontsize=FS_S, pad=20)


def extra_tpm_pilot(fig):
    _tpm_panel(fig, "pilot", "pilot")


def extra_tpm_passenger(fig):
    _tpm_panel(fig, "passenger", "passengers")


def extra_tpm_other(fig):
    _tpm_panel(fig, "other TEs (random)", "other TEs")


def panel_d(fig):
    """TPM summed over the expressed copies of the pilot and of the passengers, WT and +dim2 (log scale), with the
    family-level TEcount DESeq2 result for the same group (log2FC shrunk, BH padj; RNA_07). The TPM ratio and the
    DESeq2 log2FC are two views of the same change: x0.50 = log2FC -1."""
    if not os.path.exists(src("ctpm")):
        return _missing(fig, "ctpm")
    d = pd.read_csv(src("ctpm"), sep="\t", dtype={"fam": str})
    d = d[d[D_EXPRESSED].astype(str).str.lower().eq("true")]
    d = d.assign(TPM_WT=d[["TPM_" + c for c in W]].mean(axis=1),
                 TPM_dim2=d[["TPM_" + c for c in D]].mean(axis=1))
    de = pd.read_csv(src("te"), sep="\t") if os.path.exists(src("te")) else None
    ax = fig.add_axes([0.26, 0.21, 0.7, 0.52])
    w = 0.36
    for k, grp in enumerate(D_GROUPS):
        x = d[d.group == grp]
        col = style.RNA_GROUP_COLORS.get(grp, "#9a9a9a")
        tpm_wt = x.TPM_WT.sum()
        tpm_dim2 = x.TPM_dim2.sum()
        mean_wt = x.TPM_WT.mean()
        mean_dim2 = x.TPM_dim2.mean()
        for j_, (g, c_, tpm_val, mean_val) in enumerate((("WT", "TPM_WT", tpm_wt, mean_wt), ("+dim2", "TPM_dim2", tpm_dim2, mean_dim2))):
            ax.bar(k + (j_ - 0.5) * (w + 0.04), max(tpm_val, D_PSEUDO), w, color=col,
                   alpha=1.0 if g == "WT" else 0.45, edgecolor=col, lw=0.6)
        lab = ""
        if de is not None:                                  # same group, family-level TEcount counts
            r = de[(de.run == "grouped") & (de.feature == grp.replace(" ", "_"))]
            if len(r):
                lab = f"median {float(r.log2FC_shrunk.iloc[0]):.2f}\np {float(r.padj.iloc[0]):.1e}"
        ax.text(k, max(tpm_wt, tpm_dim2) * 1.6, lab, ha="center", va="bottom", fontsize=FS_XS)
        ax.text(k, max(tpm_wt, tpm_dim2) * 2.8, f"mean {mean_dim2:.1f}", ha="center", va="bottom", fontsize=FS_XS, style="italic")
    ax.set_yscale("log")
    ax.set_xticks(range(len(D_GROUPS)), [g + "s" if g == "passenger" else g for g in D_GROUPS], fontsize=FS_S)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(D_GROUPS) - 0.4)
    ax.set_ylim(top=ax.get_ylim()[1] * 25)
    ax.set_ylabel("TPM", fontsize=FS_S)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(fc="#8a8a8a", label="WT"), Patch(fc="#8a8a8a", alpha=0.45, label="+dim2")],
              loc="upper left", frameon=False, fontsize=FS_XS, handlelength=0.9, borderaxespad=0.1)


def panel_e(fig):
    """5mC WT vs +dim2 per copy, paired Wilcoxon per group. E_ALL_COPIES: every pilot / passenger copy with 5mC
    data (>= E5_MIN_LEN bp) plus an other-TE control matched on length and CpG density; otherwise the
    expressed copies of the extra tpm_* panels."""
    groups = GROUPS
    if E_ALL_COPIES and os.path.exists(src("all5mC")):
        c = pd.read_csv(src("all5mC"), sep="\t")
        groups = [(g, lab, globals()[col]) for g, lab, col in E5_GROUPS]
    else:
        c = _copies()
    if c is None:
        return _missing(fig, "copies")
    ax = fig.add_axes([0.12, 0.17, 0.86, 0.64])
    rng = np.random.default_rng(8)
    for k, (grp, lab, col) in enumerate(groups):
        x = c[c.group == grp].dropna(subset=["meth_WT", "meth_dim2"])
        a, b = x.meth_WT.to_numpy(), x.meth_dim2.to_numpy()
        off = 2.6 * k
        jit = rng.uniform(-0.07, 0.07, len(a))
        alpha = 0.6 if len(a) <= 20 else 0.18
        ex = (x.expressed.astype(str).str.lower() == "true").to_numpy() if "expressed" in x.columns \
            else np.zeros(len(a), bool)
        for j0, y0, y1, e_ in zip(jit, a, b, ex):                  # expressed copies in colour, the rest in grey
            ax.plot([off + j0, off + 1 + j0], [y0, y1], color=col if e_ else E5_COL_SILENT, lw=0.5 if e_ else 0.4,
                    alpha=0.75 if e_ else alpha, zorder=2.5 if e_ else 1)
        for i, (v, cc) in enumerate(((a, COL_WT), (b, COL_DIM2))):
            ax.boxplot(v, positions=[off + i], widths=0.45, showfliers=False, patch_artist=True, zorder=2,
                       boxprops={"facecolor": "none", "lw": 0.6}, medianprops={"color": "black", "lw": 1.0},
                       whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
            ax.scatter(off + i + jit[~ex], v[~ex], s=3, color=E5_COL_SILENT, lw=0.15, edgecolor="#9a9a9a", zorder=2.2)
            ax.scatter(off + i + jit[ex], v[ex], s=5 if ex.sum() <= 20 else 4, color=cc, lw=0.2, edgecolor="black",
                       zorder=3)
        P = stats.wilcoxon(a, b).pvalue if len(a) > 1 else np.nan
        mean_a = a.mean()
        mean_b = b.mean()
        ax.text(off + 0.5, 1.0, f"{lab.split(chr(10))[0]}\nmedian Δ {np.median(b - a):+.1f}\nmean Δ {mean_b - mean_a:+.1f}\n"
                                f"{_ptxt(P)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=FS_XS, color=col if grp.startswith("other TEs") is False else "#555555")
    ax.set_xticks([2.6 * k + i for k in range(len(groups)) for i in (0, 1)], ["WT", "+dim2"] * len(groups))
    ax.set_xlim(-0.5, 2.6 * (len(groups) - 1) + 1.5)
    ax.set_ylim(0, 100)
    ax.set_ylabel("CpG methylation (5mC %)")
    ax.spines[["top", "right"]].set_visible(False)
    if E_ALL_COPIES and "expressed" in c.columns:
        from matplotlib.lines import Line2D
        ax.legend(handles=[Line2D([], [], color=COL_PASS, lw=1.0, label="expressed copy (≥ 1 CPM in ≥ 2/3 reps)"),
                           Line2D([], [], color=E5_COL_SILENT, lw=1.0, label="not detected as expressed")],
                  loc="upper left", frameon=False, fontsize=FS_XS, handlelength=1.4, borderaxespad=0.2)


def extra_waterfall(fig):
    """waterfall: log2(+dim2 / WT) TPM per expressed passenger copy, sorted; bar colour = methylation gain / no gain."""
    if not os.path.exists(src("split")):
        return _missing(fig, "split")
    s = pd.read_csv(src("split"), sep="\t")
    s["ratio"] = np.log2((s.TPM_dim2_mean + C_PSEUDO) / (s.TPM_WT_mean + C_PSEUDO))
    s = s.sort_values(C_SORT_BY, ascending=C_SORT_BY == "ratio").reset_index(drop=True)
    ax = fig.add_axes([0.12, 0.18, 0.86, 0.66])
    x = np.arange(len(s))
    gain, thr = _gain(s)
    ax.bar(x, s.ratio, 0.85, color=np.where(gain, COL_GAIN, COL_PASS), lw=0)
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xlim(-1, len(s))
    ax.set_xticks([])
    by = "the ratio" if C_SORT_BY == "ratio" else ("expression in +dim2" if C_SORT_BY == "TPM_dim2_mean"
                                                   else "expression in WT")
    ax.set_xlabel(f"expressed passenger copies (n = {len(s)}), sorted by {by}")
    ax.set_ylabel("log2 (TPM +dim2 / TPM WT)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(color=COL_PASS, label=f"no gain (≤ {thr:.1f} % points, n = {int((~gain).sum())})"),
                       Patch(color=COL_GAIN, label=f"gain (> {thr:.1f} % points, n = {int(gain.sum())})")],
              loc="lower right", frameon=False, fontsize=FS_XS)
    ax.text(0.6, 0.97, "< 0: lower in +dim2", transform=ax.transAxes, ha="center", va="top", fontsize=FS_XS,
            color="#555555")
    ax.set_title("expressed passenger copies: +dim2 / WT expression and CpG methylation gain", fontsize=FS_S,
                 loc="left", pad=3)


def extra_split(fig):
    if not (os.path.exists(src("split")) and os.path.exists(src("summary"))):
        return _missing(fig, "split")
    s = pd.read_csv(src("split"), sep="\t")
    sm = pd.read_csv(src("summary"), sep="\t")
    ax = fig.add_axes([0.2, 0.26, 0.75, 0.52])
    _, thr = _gain(s)
    cls = ["no gain", "gain"]
    labs = [f"no gain\n(≤ {thr:.1f})", f"gain\n(> {thr:.1f})"]
    rng = np.random.default_rng(5)
    for i, (k, col) in enumerate(zip(cls, (COL_PASS, COL_GAIN))):
        v = s.loc[s["class"] == k, "log2FC_shrunk"].dropna().to_numpy()
        ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, patch_artist=True,
                   boxprops={"facecolor": col, "alpha": 0.45, "lw": 0.5}, medianprops={"color": "black", "lw": 0.8},
                   whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=col, lw=0, alpha=0.8, zorder=3)
        r = sm[sm["class"] == k]
        if len(r):
            ax.text(i, 1.0, f"n = {len(v)}\n{r.share_of_passenger_CPM_WT_pct.iloc[0]:.0f} → "
                            f"{r.share_of_passenger_CPM_dim2_pct.iloc[0]:.0f} %", transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=FS_XS)
    a = s.loc[s["class"] == cls[1], "log2FC_shrunk"].dropna()
    b = s.loc[s["class"] == cls[0], "log2FC_shrunk"].dropna()
    P = stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan
    ax.text(0.5, 0.04, f"Mann-Whitney P = {P:.1e}", transform=ax.transAxes, ha="center", fontsize=FS_XS)
    fam = sm[sm["class"].str.startswith("all")]
    if len(fam):
        ax.text(0.5, -0.36, f"passenger family: +dim2 / WT = {fam.dim2_over_WT.iloc[0]:.2f}",
                transform=ax.transAxes, ha="center", fontsize=FS_XS, color="#555555")
    ax.axhline(0, color="grey", lw=0.5, ls=":")
    ax.set_xticks([0, 1], labs)
    ax.set_xlabel("Δ CpG methylation (% points)", labelpad=1, fontsize=FS_S)
    ax.set_ylabel("RNA log2FC (+dim2 / WT)")
    ax.spines[["top", "right"]].set_visible(False)


def extra_read_mappability(fig):
    """% of the read pairs aligned to each expressed copy that are uniquely mapped (WT), per group. Only the
    detected copies have reads to count, so panel a (k-mer based) covers every copy instead."""
    if not os.path.exists(src("rmap")):
        return _missing(fig, "rmap")
    m = pd.read_csv(src("rmap"), sep="\t")
    g_, _ = _gain(m)
    m["cat"] = np.where(m.group == "pilot", "pilot",
                        np.where(m.group == "passenger", np.where(g_, "pass.\ngain", "pass.\nno gain"), "other\nTEs"))
    cats = ["pilot", "pass.\nno gain", "pass.\ngain", "other\nTEs"]
    cols = [COL_PILOT, COL_PASS, COL_GAIN, "#9a9a9a"]
    ax = fig.add_axes([0.24, 0.26, 0.72, 0.52])
    rng = np.random.default_rng(6)
    for i, (k, c) in enumerate(zip(cats, cols)):
        v = m.loc[m.cat == k, "pct_unique_WT"].dropna().to_numpy()
        if not len(v):
            continue
        ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, patch_artist=True,
                   boxprops={"facecolor": c, "alpha": 0.4, "lw": 0.5}, medianprops={"color": "black", "lw": 0.8},
                   whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=3, color=c, lw=0, alpha=0.8, zorder=3)
        ax.text(i, 1.0, f"{len(v)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS)
    ax.set_xticks(range(len(cats)), cats, fontsize=FS_XS)
    ax.set_ylim(0, 102)
    ax.set_ylabel("uniquely mapped (% of aligned pairs)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("mappability, WT", fontsize=FS_S, pad=8)


def extra_profile(fig):
    """Fig 2f for the 5 expressed copies with full ORF1 + ORF2, with the unique-read coverage (dashed); drawn with the
    Fig 2 function from this figure's source files."""
    import Fig2
    keys = {"i_full": src("prof"), "i_reg_full": src("prof_reg")}
    old_src, old_u = Fig2.src, dict(Fig2.I_SHOW_UNIQUE)
    Fig2.src = lambda k: keys.get(k, old_src(k))
    Fig2.I_SHOW_UNIQUE["full_ORF"] = True
    try:
        Fig2.panel_i(fig, "full_ORF")
    finally:
        Fig2.src, Fig2.I_SHOW_UNIQUE = old_src, old_u
    for ax in fig.axes:                                         # a little more room for the y labels
        b = ax.get_position()
        ax.set_position([b.x0 + 0.02, b.y0, b.width - 0.02, b.height])
    if fig.legends:                                             # legend in one row between the RNA track and the ORF strip
        h, l = fig.axes[0].get_legend_handles_labels()
        for lg in list(fig.legends):
            lg.remove()
        fig.legend(h, l, loc="center", bbox_to_anchor=(0.48, 0.158), ncol=4, frameon=False, fontsize=FS_XS,
                   handlelength=1.8, columnspacing=1.2)


PANELS = {"a": (panel_a, (W_AB, ROW_H["abc"] * H_A)), "b": (panel_b, (W_AB, ROW_H["abc"] * (1 - H_A))),
          "c": (panel_c, (PAGE_W - W_AB, ROW_H["abc"])),
          "d": (panel_e, (W_E, ROW_H["de"]))}          # page d = panel_e (5mC per copy); panel_d is now Fig 2f
#      row: (height key, [columns]); a tuple = panels stacked in one column, None = the width left over in the row
ROWS = [("abc", [("a", "b"), "c"]), ("de", ["d", None])]
def extra_5mC_density(fig):
    """methylation change (+dim2 - WT) of the passenger copies, split by whether the copy is detected as expressed,
    with the pilot and the matched other-TE control as references (panel-e copy set, >= E5_MIN_LEN bp). Ridgeline:
    one filled density per set, dashed line = median, so the sets do not overlap."""
    if not os.path.exists(src("all5mC")):
        return _missing(fig, "all5mC")
    d = pd.read_csv(src("all5mC"), sep="\t")
    d["expressed"] = d.expressed.astype(str).str.lower() == "true"
    p_ = d[d.group == "passenger"]
    sets = [(p_[p_.expressed].delta5mC, "passenger\nexpressed", COL_PASS),
            (p_[~p_.expressed].delta5mC, "passenger\nnot expressed", COL_PASS),
            (d.loc[d.group == "pilot", "delta5mC"], "pilot", COL_PILOT),
            (d.loc[d.group == "other TEs (matched)", "delta5mC"], "other TEs\n(matched)", COL_RAND)]
    ax = fig.add_axes([0.26, 0.17, 0.71, 0.76])
    grid = np.linspace(D5_XLIM[0], D5_XLIM[1], 400)
    dens = []
    for v, _, _ in sets:
        v = v.dropna().to_numpy(float)
        dens.append(stats.gaussian_kde(v, bw_method=D5_BW)(grid) if len(v) >= 3 else np.zeros_like(grid))
    scale = D5_ROW / max(x.max() for x in dens)
    for i, ((v, lab, col), y) in enumerate(zip(sets, dens)):
        v = v.dropna().to_numpy(float)
        base = (len(sets) - 1 - i) * D5_ROW
        ax.fill_between(grid, base, base + y * scale, color=col, alpha=0.55, lw=0, zorder=2 + i * 0.01)
        ax.plot(grid, base + y * scale, color=col, lw=0.7, zorder=2.5 + i * 0.01)
        ax.plot([np.median(v)] * 2, [base, base + D5_ROW * 0.92], color="black", lw=0.7, ls="--", zorder=3)
        ax.text(-0.02, base + D5_ROW * 0.35, f"{lab}\n(n = {len(v)})", transform=ax.get_yaxis_transform(),
                ha="right", va="center", fontsize=FS_XS, color=col)
        ax.text(np.median(v), base + D5_ROW * 0.95, f"{np.median(v):+.0f}", ha="center", va="bottom",
                fontsize=FS_XS, zorder=3)
    ax.axvline(GAIN_PP, color="#999999", lw=0.5, ls=":", zorder=1)
    ax.text(GAIN_PP, 1.0, f" gain > {GAIN_PP} pts", transform=ax.get_xaxis_transform(), fontsize=FS_XS,
            color="#888888", ha="left", va="top")
    ax.set_xlim(*D5_XLIM)
    ax.set_ylim(-D5_ROW * 0.05, len(sets) * D5_ROW)
    ax.set_yticks([])
    ax.set_xlabel("Δ CpG methylation, +dim2 − WT (percentage points)")
    ax.spines[["top", "right", "left"]].set_visible(False)


EXTRAS = {"group_TPM": (panel_d, (W_D, ROW_H["de"])),     # TPM per group (former page d, now Fig 2f)
          "waterfall": (extra_waterfall, (100, 62)), "split": (extra_split, (45, 62)),
          "read_mappability": (extra_read_mappability, (45, 62)), "5mC_density": (extra_5mC_density, (88, 62)),
          "tpm_pilot": (extra_tpm_pilot, (34, 60)), "tpm_passenger": (extra_tpm_passenger, (34, 60)),
          "tpm_other": (extra_tpm_other, (34, 60)), "profile": (extra_profile, (PAGE_W, 70))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p, extra=False):
    fn, (w, h) = (EXTRAS if extra else PANELS)[p]
    fig = plt.figure(figsize=(w * MM, h * MM))
    fn(fig)
    save(fig, f"{FIG}_extra_{p}" if extra else f"{FIG}{p}")


def draw_page():
    fig = plt.figure(figsize=(PAGE_W * MM, sum(ROW_H.values()) * MM))
    def draw_into(sfig, lab):
        PANELS[lab][0](sfig)
        sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    rows = fig.subfigures(len(ROWS), 1, height_ratios=[ROW_H[r] for r, _ in ROWS], hspace=0.0)
    for sf_row, cols in zip(np.atleast_1d(rows), [c for _, c in ROWS]):
        def width(c):
            return PANELS[c[0] if isinstance(c, tuple) else c][1][0] if c else 1
        left = PAGE_W - sum(width(c) for c in cols if c)
        w = [width(c) if c else max(left, 1) for c in cols]
        subs = sf_row.subfigures(1, len(cols), width_ratios=w, wspace=0.0) if len(cols) > 1 else [sf_row]
        for sfig, col in zip(np.atleast_1d(subs), cols):
            if col is None:
                continue
            if isinstance(col, tuple):                       # panels stacked in one column
                hs = [PANELS[l][1][1] for l in col]
                for sub2, lab in zip(sfig.subfigures(len(col), 1, height_ratios=hs, hspace=0.0), col):
                    draw_into(sub2, lab)
            else:
                draw_into(sfig, col)
    save(fig, FIG)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANELS))
    ap.add_argument("--extra", choices=list(EXTRAS))
    ap.add_argument("--source-only", action="store_true")
    a = ap.parse_args()
    if a.panel or a.extra:
        draw_panel(a.extra or a.panel, extra=bool(a.extra))
        return
    if os.path.isdir(LOCAL_OUT):
        build_source()
    if a.source_only:
        return
    for p in PANELS:
        draw_panel(p)
    for p in EXTRAS:
        draw_panel(p, extra=True)
    draw_page()


if __name__ == "__main__":
    sys.exit(main())
