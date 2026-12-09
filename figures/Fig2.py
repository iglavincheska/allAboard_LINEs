#!/usr/bin/env python3
"""Figure 2 — new TE insertions in IPO323 WT and the fam_1058 LINE driving them; expression in the parents

  a  family of the unique new TE insertions of IPO323 WT (T27 populations + single colonies), pie
  b  pairwise identity between the insertions (blastn, pairs aligned over < MIN_COV of the shorter sequence = grey),
     ordered by the UPGMA tree; strips = family and sequence group (>= 99 % identity)
  c  insertion length per family as % of the family consensus (dots = unique insertions, bar = median, number on
     top = copies; dashed = 100 %); grey columns (right axis) = consensus length (bp)
  d  the same insertions, length in bp (log scale); c and d are one column of the page, c above d
  e  the transposed fam_1058 copy (active copy): ORFs with start (ATG, triangle) and stop codons (bar; positions
     below; the ORF2 ATG overlaps the ORF1 stop: ATGTTAG), RT / EN domains, YxDD; below, the stretch each sequence
     group shares with it (bar = aligned region, label = group, n, families, identity %)
  f  expression of the pilot and the passengers: family-level TEcount TPM per family (RNA_05), WT and +dim2
     (log scale), with n = copies of the family at >= 1 CPM in >= 2/3 replicates, the TPM ratio and the
     family-level TEcount DESeq2 log2FC / padj (RNA_07) above the bars
  g  CpG methylation along the fam_1058 copies with a full ORF1 + ORF2 (F_PROFILE_SET; the 5 copies of Supp Table
     5b), IPO323 WT vs +dim2, 3'-aligned onto the active copy (line = mean of 3 replicates); ORF track below.
     RNA coverage over the same copies is Supp Fig 6 --extra profile
  h  Δ CpG methylation per copy (+dim2 − WT) of every pilot and passenger copy >= 500 bp with 5mC data, and
     of an other-TE control matched on copy length and CpG density (RNA_02 MATCH_*; box = median and IQR, dots = copies)
  i  passenger copies with both a log2FC and a Δ5mC, expressed in the WT parent: RNA log2FC (+dim2 / WT, DESeq2,
     ashr-shrunk) against Δ5mC, coloured by their expression in WT (I_COLOR_BY_CPM; I_SHOW_SILENT adds the copies
     not expressed in WT in grey). Line = linear fit with its 95 % confidence band
Page: row 1 a | b | c over d; row 2 e | f; row 3 g | h | i. Source-data file names keep the letters of the earlier
layout (FILES), e.g. f reads Fig2e_TPM_copies / Fig2e_TEcount_groups, g reads Fig2i_fam1058_*.
Panels of the earlier layout are kept as functions and drawn with --extra, not on the page: the Δ5mC ridgeline
  (delta_density, the former h), the expression panels
  (pilot / passenger detection and TPM -> Supp Fig 6), log2FC per group, log2FC vs Δ5mC for all groups, the 5mC
  classes of the expressed passenger copies (silenced / escaped, RNA_02), and the RNA + 5mC profile.

Steps (as for Fig 1):
  1. source data : FINAL/local/out/LINEs + out/RNA -> figures/source_data/Fig2/Fig2<panel>_*.tsv
  2. plots       : each panel from its source data -> figures/output/Fig2<panel>.pdf/.png and the page
                   (183 x 247 mm) -> figures/output/Fig2.pdf/.png
Usage:
  python Fig2.py                 rebuild source data (if FINAL/local/out exists) and draw all panels + the page
  python Fig2.py --panel h       draw one panel from the existing source data
  python Fig2.py --source-only   only rebuild the source data
Upstream: LINE_00_insertion_fasta.py + LINE_01_insertions.py (a-d; local/out/LINEs/),
          RNA_01_deseq2_IPO323.R (per-copy DESeq2) + RNA_07_deseq2_TEcount_family_IPO323.R (family / group DESeq2,
          panel e) + RNA_02_TE_expression_IPO323.py + RNA_03_TPM_IPO323.py (e-i; local/out/RNA/).
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
FIGURE_INPUTS_ROOT selects prepared external figure inputs.
"""
import os
import re
import sys
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style                                                      # shared colours (figures/style.py)
from figure_helpers import clean_axes as _clean

FIG = "Fig2"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
LINES_OUT = os.path.join(LOCAL_OUT, "LINEs")
RNA_OUT = os.path.join(LOCAL_OUT, "RNA")
TE_LIBRARY = f"{FIGURE_INPUTS}/data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta"
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")

# ---- style: MetBrewer Signac; Nature Communications artwork specs
FS_L, FS_M, FS_S, FS_XS, FS_PANEL = 7, 7, 6, 5, 8
COL_WT, COL_DIM2 = style.COL_MINUS, style.COL_PLUS               # IPO323 WT = no functional dim2; +dim2
GENO_COLORS = {"WT": COL_WT, "+dim2": COL_DIM2}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.labelsize": FS_S, "ytick.labelsize": FS_S, "axes.labelsize": FS_M, "legend.fontsize": FS_S})
MM = 1 / 25.4

# ---- page layout (mm): 183 x 247; four rows: a b c | d e | f g h | i
PAGE_W, PAGE_H = 183, 247
ROW_H = {"abcd": 66, "ef": 58, "ghi": 58}            # one row per group of panels (mm)
W_ROW1 = {"a": 44, "cd": 62}          # b gets the rest of row 1 (c and d are stacked in one column)
W_ROW2 = {"f": 62}                    # f = Supp Fig 6 panel d at its own width; e (structure) gets the rest
W_ROW3 = {"g": 74, "h": 44}           # g = 5mC profile, h = Δ5mC per group; i gets the rest of row 3
# page rows: (ROW_H key, columns); a column is one panel letter or a tuple of letters stacked top to bottom
ROWS = [("abcd", ["a", "b", ("c", "d")]), ("ef", ["e", "f"]), ("ghi", ["g", "h", "i"])]

# ---- panel parameters
PASSENGERS = ["fam_148", "fam_164", "fam_1222"]
PASSENGER_FAMS = ["148", "164", "1222"]        # g/h: family numbers of the passengers
FAM_SHOWN = ["fam_1058"] + PASSENGERS          # a, b: other families pooled as "other"
B_RELATIVE = True                              # b: length as % of the family consensus (right axis: consensus bp)
B_SHOW_OTHER = True                            # b: include the pooled "other" families
C_VMIN = 70                                    # c (and d): identity colour scale lower limit (%)
C_DARK = "#3f9b84"                             # c/d: dark end of the identity scale (lighter than before)
C_NAN = "#ebebeb"                              # c: pairs not aligned over >= MIN_COV
A_START = 20                                   # a: start angle (small slices end up on the right)
A_MIN_INSIDE = 0.06                            # a: slices below this fraction get their number outside
D_N_GROUPS = None                              # d: sequence groups drawn under the element (None = all)
D_ROW_STEP = 0.55                              # d: vertical distance between group rows (element row = 1)
D_BAR_H = 0.34                                 # d: height of a group bar
C_N_GROUPS = 8                                 # c: groups with their own colour in the group strip (rest grey)
C_LOW = "#e3f0d3"                              # c: colour at C_VMIN (lightest green)
D_DOMAIN_COLORS = {"RT": style.sig(11), "EN": style.sig(12)}
D_MOTIF_COLOR = style.sig(4)
D_START_COLOR, D_STOP_COLOR = "black", "#b2182b"   # d: ATG triangle / stop-codon bar on the ORFs
E_GROUPS = ["pilot", "passenger"]                # e: pilot = fam_1058; passenger = fam_148 + fam_164 + fam_1222
E_TITLES = {"pilot": "pilot (fam_1058)", "passenger": "passenger\n(fam_148/164/1222)"}
E_SAVE_VERSIONS = ["cpm", "tpm", "family", "family_all"]  # extra versions of e saved as Fig2e_<name> (e.g. ["cpm", "stack", "bars", "venn"])
E_STYLE = "split"          # e on the page: "split" (pilot family-level TEcount + passengers copy-level), "cpm" (% of copies at >= 1 CPM, the f-h rule), "stack" (exclusive classes), "bars" (nested bars, quantified = >= 1 CPM AND in min) or "venn" (min / max /
                           # >= 1 CPM as three sets, CPM without the min requirement); both are saved as Fig2e_bars / _venn
# "stack": mutually exclusive classes per copy (share of all copies, counts in the segments)
# colour = group colour (pilot purple, passenger green), shade = class (alpha)
E_INTACT_HATCH = "////"        # e: hatch marking the "both ORFs intact" part of the pilot bar
E_TE_RUN = "grouped"           # e (split): run of the TEcount DESeq2 table used for the pilot (grouped / family)
E_TE_PILOT = "pilot"           # e (split): feature of that run shown on the left axis
E_TPM_GROUPS = ["pilot", "passenger"]   # e (tpm): one panel per group, own y axis (the levels differ ~300-fold)
E_TPM_EXPRESSED = True     # e (tpm / family): only the expressed copies (the fh_set of RNA_02); False = all
E_TPM_PSEUDO = 0.01        # e (tpm): added before the log axis (a few copies are 0 TPM in one genotype)
E_FAM_LEVEL = "group"      # e (family): x axis = "group" (pilot / passenger), "family" (E_FAM_ORDER) or
#                            "all" (every TE family with an expressed copy, sorted by TPM; one row per genotype)
E_FAM_LABEL = ["1058", "148", "164", "1222"]   # e (family, "all"): the only families labelled on the x axis
I_STYLE = "scatter"        # g: "scatter" (passenger copies: 5mC change vs expression in WT) or "groups" (box per group)
I_MIN_LEN = 500            # i (scatter): shortest copy kept (bp). Copies under ~500 bp have few CpG sites, so their
#                            5mC change is noisy; 500 is the MATCH_MIN_LEN of RNA_02, so i and h use the same cut
#                            and differ only in requiring expression and a log2FC (0 = no filter)
I_PSEUDO = 0.01            # g (scatter): CPM pseudocount for the log x axis
# ---- f: CpG methylation profile of the pilot copies with a full ORF1 + ORF2
F_PROFILE_SET = "full_ORF"     # f: copy set of the profile ("fh", "max_WT" or "full_ORF" = the 5 intact copies)
F_LW = 1.8                     # f: line width of the two genotype curves
# ---- g / h: methylation change per copy, pilot / passenger / matched other TEs (every copy with 5mC data)
G5_GROUPS = [("pilot", "pilot"), ("passenger", "passenger"), ("other TEs (matched)", "other TEs\n(matched)")]
#                          g/h copy set, length filter and matched control: RNA_02 (MATCH_MIN_LEN, MATCH_*_SCALE)
H5_BW, H5_XLIM = 0.25, (-20, 90)         # h: KDE bandwidth and x range
# ---- extra: 5mC classes of the expressed passenger copies (RNA_02 passenger_5mC_class: silenced = Δ5mC > 10 points,
#      escaped = <= 10 points)
I_CLUST_NAMES = ["silenced", "escaped"]        # RNA_02 passenger_5mC_class values, in plot order
I_CLUST_COLORS = [style.sig(4), style.RNA_GROUP_COLORS["passenger"]]
I_SILENT = "#c7c7c7"       # i (scatter): colour of the copies not expressed in WT (I_SHOW_SILENT)
I_SHOW_SILENT = False      # g (scatter): also draw the copies not expressed in WT (grey). Few of them have a
#                            log2FC at all (DESeq2 needs >= 10 reads), and those sit at log2FC ~ 0 by shrinkage
I_COLOR_BY_CPM = True      # g (scatter): colour the copies by their expression in WT (log scale) instead of one
#                            flat colour — the gradient along the diagonal is the WT-expression effect
I_CMAP = LinearSegmentedColormap.from_list("g_cpm", ["#f0e2a8", style.RNA_GROUP_COLORS["passenger"], "#123b33"])
E_FAM_ORDER = ["1058", "148", "164", "1222"]   # e (family): TE families, when E_FAM_LEVEL = "family"
E_FAM_GROUP = {"1058": "pilot", "148": "passenger", "164": "passenger", "1222": "passenger"}
E_FAM_GROUP_ORDER = ["pilot", "passenger"]     # e (family): groups, when E_FAM_LEVEL = "group"
E_PILOT_COPIES = f"{LOCAL_OUT}/TE/fam1058_parents/fam1058_engines_copies.tsv"   # LINE_03: intact ORFs
E_PILOT_GENOME = "IPO323 WT parent"
E_STACK = [("quantified", "≥ 1 CPM, unique reads", 1.0),
           ("min_low", "unique reads, < 1 CPM", 0.65),
           ("multi_cpm", "≥ 1 CPM, multimappers only", 0.42),
           ("multi_low", "multimappers only, < 1 CPM", 0.22),
           ("none", "no reads", None)]
E_NONE_COLOR = "#e5e5e5"
E_VENN_COLORS = {"min": style.sig(13), "max": style.sig(9), "cpm": style.sig(6)}
FG_GROUPS = ["pilot", "passenger", "other TEs"]
H_GROUPS = ["passenger", "pilot"]               # h: groups drawn (add "other TEs" to include them)
H_POINT_SIZE = 3                               # h: marker size of the non-pilot copies
H_FIT = "linear"                               # h: "linear" (OLS + 95 % CI band) or "lowess" (needs statsmodels)
H_LOWESS_FRAC = 0.5
I_PROFILE_SET = "full_ORF"                     # i (extra RNA_profile) and f: copy set of the profile. Only
                                               # "full_ORF" (the 5 expressed copies with full ORF1 + ORF2) is built
                                               # by RNA_02; see I_SET_KEYS for the sets of the earlier version
I_SHOW_UNIQUE = {"full_ORF": False}                  # i: dashed line = uniquely mapped reads, per copy set
I_TRACK_RATIO = 1.0                            # i: height of the 5mC track (top) relative to the RNA track (below)
I_METH_YLIM = (0, 100)                         # i: 5mC axis range (%)
I_SMOOTH_BINS = 3                              # i: rolling mean over this many 25-bp bins (1 = none)

FILES = {"a": "Fig2a_insertion_families.tsv", "b": "Fig2b_insertion_lengths.tsv",
         "c": "Fig2c_identity_matrix.tsv", "c_ann": "Fig2c_insertion_annotation.tsv",
         "d": "Fig2d_fam1058_structure.tsv", "d_hits": "Fig2d_group_hits.tsv",
         "e": "Fig2e_expressed_copies.tsv", "e_intact": "Fig2e_pilot_intact_copies.tsv",
         "e_te": "Fig2e_TEcount_groups.tsv", "e_tpm": "Fig2e_TPM_copies.tsv",
         "f_tpm": "Fig2f_TEcount_family_TPM.tsv",
         "g_pass": "Fig2i_passenger_5mC_vs_expression.tsv", "clust": "Fig2i_passenger_5mC_classes.tsv", "all5mC": "Fig2gh_copies_5mC.tsv", "e_venn": "Fig2e_expressed_copies_overlap.tsv", "fgh": "Fig2fgh_copies_log2FC_5mC.tsv", "fgh_tests": "Fig2fgh_tests.tsv",
         "i_full": "Fig2i_fam1058_profile_bins_fullORF.tsv", "i_reg_full": "Fig2i_fam1058_regions_fullORF.tsv"}
# RNA_02 writes the profile only for the copy set(s) in its PROFILE_SETS ("full_ORF"); the "fh" and "max_WT" sets of
# the earlier version are switched back on there, and their keys added here, if they are ever needed again
I_SET_KEYS = {"full_ORF": ("i_full", "i_reg_full")}


def src(key):
    return os.path.join(SRC, FILES[key])


def fam_short(f):
    return f if f in FAM_SHOWN else "other"


# =====================================================================================================
# 1. source data
# =====================================================================================================
def consensus_lengths():
    """fam_<N> -> length (bp) of the family consensus in the TE library."""
    out, name, n = {}, None, 0
    if not os.path.exists(TE_LIBRARY):
        if "FIGURE_INPUTS_ROOT" in os.environ:
            raise FileNotFoundError(f"Missing prepared TE library: {TE_LIBRARY}")
        print(f"  WARNING: {TE_LIBRARY} not found -> no consensus lengths (b)")
        return out
    for line in open(TE_LIBRARY):
        if line.startswith(">"):
            if name:
                out[name] = n
            m = re.search(r"family_(\d+)", line, re.I)
            name, n = (f"fam_{m.group(1)}" if m else None), 0
        else:
            n += len(line.strip())
    if name:
        out[name] = n
    return out


def leaf_order(nwk_path):
    """insertion ids in the order of the UPGMA tree written by LINE_01 (leaf = <cluster id>_<family>)."""
    txt = open(nwk_path).read()
    leaves = re.findall(r"[(,]([^(),:;]+):", txt)
    return [re.match(r"(cluster\d+)", x).group(1) for x in leaves]


def build_source():
    os.makedirs(SRC, exist_ok=True)
    ig_path = os.path.join(LINES_OUT, "05.LINEs.1_insertion_groups.tsv")
    if os.path.exists(ig_path):
        ig = pd.read_csv(ig_path, sep="\t")
        ig["family_shown"] = ig.family_label.map(fam_short)
        # a
        a = ig.family_label.value_counts().rename_axis("family_label").reset_index(name="n")
        a["family_shown"] = a.family_label.map(fam_short)
        a["pct"] = 100 * a.n / a.n.sum()
        a.to_csv(src("a"), sep="\t", index=False, float_format="%.4g")
        # b
        cons = consensus_lengths()
        ig["consensus_len"] = ig.family_label.map(cons)
        ig["pct_of_consensus"] = 100 * ig.length / ig.consensus_len
        ig[["id", "family_label", "family_shown", "seq_group", "found_in", "replicate", "length", "consensus_len",
            "pct_of_consensus"]].to_csv(
            src("b"), sep="\t", index=False)
        # c
        I_ = pd.read_csv(os.path.join(LINES_OUT, "05.LINEs.1_identity_matrix.tsv"), sep="\t", index_col=0)
        nwk = os.path.join(LINES_OUT, "05.LINEs.1_UPGMA.nwk")
        order = [x for x in leaf_order(nwk) if x in I_.index] if os.path.exists(nwk) else list(I_.index)
        I_.loc[order, order].to_csv(src("c"), sep="\t")
        ig.set_index("id").loc[order, ["family_label", "family_shown", "seq_group", "length"]].reset_index().to_csv(
            src("c_ann"), sep="\t", index=False)
    else:
        print(f"  WARNING: {ig_path} not found (run LINE_00 + LINE_01) -> a-c not rebuilt")
    # d
    st = os.path.join(LINES_OUT, "05.LINEs.1_engine_structure.tsv")
    if os.path.exists(st):
        pd.read_csv(st, sep="\t").to_csv(src("d"), sep="\t", index=False)
        h = pd.read_csv(os.path.join(LINES_OUT, "05.LINEs.1_3prime_vs_fam1058_hsps.tsv"), sep="\t")
        g = pd.read_csv(os.path.join(LINES_OUT, "05.LINEs.1_sequence_groups.tsv"), sep="\t")
        h = h[h.strand == "+"].merge(g[["seq_group", "n", "families", "within_median_identity"]], on="seq_group",
                                     how="left")
        h["active_group"] = False
        # the group of the transposed active copy itself (not aligned by LINE_01, it is the reference): full length
        sd = pd.read_csv(st, sep="\t")
        ig_path = os.path.join(LINES_OUT, "05.LINEs.1_insertion_groups.tsv")
        if os.path.exists(ig_path) and len(sd):
            ig = pd.read_csv(ig_path, sep="\t")
            act = sd["copy"].iloc[0]
            ag = ig.loc[ig.id == act, "seq_group"]
            L = int(sd.end_nt.max())
            if len(ag) and str(ag.iloc[0]).startswith("G"):
                gr = g[g.seq_group == ag.iloc[0]]
                row = {"seq_group": ag.iloc[0], "rep_id": act, "rep_len": L, "q_start": 1, "q_end": L,
                       "fam1058_start": 1, "fam1058_end": L, "identity": 100.0, "aligned_bp": L, "strand": "+",
                       "n": int(gr.n.iloc[0]) if len(gr) else 1, "families": gr.families.iloc[0] if len(gr) else "",
                       "within_median_identity": gr.within_median_identity.iloc[0] if len(gr) else np.nan,
                       "active_group": True}
            else:                                                  # active copy not in a group (singleton)
                row = {"seq_group": "active copy", "rep_id": act, "rep_len": L, "q_start": 1, "q_end": L,
                       "fam1058_start": 1, "fam1058_end": L, "identity": 100.0, "aligned_bp": L, "strand": "+",
                       "n": 1, "families": "fam_1058", "within_median_identity": np.nan, "active_group": True}
            h = pd.concat([pd.DataFrame([row]), h], ignore_index=True)
        h.to_csv(src("d_hits"), sep="\t", index=False, float_format="%.4g")
    else:
        print(f"  WARNING: {st} not found (run LINE_01) -> d not rebuilt")
    # e-i
    for key, f in (("e", "IPO323_expressed_copies_per_family.tsv"), ("e_venn", "IPO323_expressed_copies_overlap.tsv"), ("fgh", "IPO323_groups_log2FC_5mC.tsv"),
                   ("fgh_tests", "IPO323_groups_tests.tsv"),
                   ("i_full", "IPO323_1058_profile_bins_fullORF.tsv"),
                   ("i_reg_full", "IPO323_1058_profile_regions_fullORF.tsv")):
        p = os.path.join(RNA_OUT, f)
        if os.path.exists(p):
            pd.read_csv(p, sep="\t", dtype={"family": str}).to_csv(src(key), sep="\t", index=False, float_format="%.5g")
        else:
            print(f"  WARNING: {p} not found (run RNA_01 + RNA_02) -> {FILES[key]} not rebuilt")
    # e: of the EXPRESSED pilot copies, how many have both ORFs intact (LINE_03 per-copy table; matched to the RNA
    #    copies by the largest overlap on the same contig)
    rna = os.path.join(RNA_OUT, "IPO323_TE_copies_expression.tsv")
    if os.path.exists(rna) and os.path.exists(E_PILOT_COPIES):
        t = pd.read_csv(rna, sep="\t", dtype={"family": str})
        t = t[t.family == "1058"].copy()
        c = pd.read_csv(E_PILOT_COPIES, sep="\t")
        c = c[c.genome == E_PILOT_GENOME].copy()
        loc = c["copy"].str.extract(r"^(.+):(\d+)-(\d+)")
        c["chr"], c["s"], c["e"] = loc[0], loc[1].astype(int), loc[2].astype(int)
        c["intact"] = c.ORF1_intact.astype(str).eq("True") & c.ORF2_intact.astype(str).eq("True")
        def is_intact(r):
            x = c[c.chr == r.Chr]
            if x.empty:
                return False
            ov = (x.e.clip(upper=r.End) - x.s.clip(lower=r.Start)).clip(lower=0)
            return bool(x.loc[ov.idxmax(), "intact"]) if ov.max() > 0 else False
        t["both_ORFs_intact"] = [is_intact(r) for _, r in t.iterrows()]
        rows = []
        for g, col in (("WT", "expressed_WT"), ("+dim2", "expressed_dim2")):   # RNA_02 expressed columns
            ex = t[col].astype(bool)
            rows.append({"family": "1058", "genotype": g, "copies": len(t),
                         "intact_copies": int(t.both_ORFs_intact.sum()), "expressed": int(ex.sum()),
                         "expressed_intact": int((ex & t.both_ORFs_intact).sum())})
        pd.DataFrame(rows).to_csv(src("e_intact"), sep="\t", index=False)
    else:
        print(f"  WARNING: {rna} or {E_PILOT_COPIES} not found (run RNA_02 + LINE_03) -> "
              f"{FILES['e_intact']} not rebuilt")
    # e (split): family-level TEcount DESeq2 of the TE groups (pilot / passenger / other TEs). Most pilot copies
    #            are mappable (median 86 % unique 150-mers, Supp Fig 6a), but the three copies with both ORFs
    #            intact are identical to each other (2.8 % unique 150-mers, 0 % unique read pairs) and are the
    #            source copies of the new insertions, so no per-copy value exists for exactly the copies that
    #            matter; the pilot is shown at family level while the passengers (median 99 %) stay copy-level
    te = os.path.join(RNA_OUT, "deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv")
    if os.path.exists(te):
        x = pd.read_csv(te, sep="\t")
        x = x[(x.type == "TE") & (x.run.isin(["grouped", "family"]))]
        keep = ["run", "feature", "baseMean", "log2FC_shrunk", "padj"] + [c for c in x.columns
                                                                         if c.startswith("IPO323_")]
        x[keep].to_csv(src("e_te"), sep="\t", index=False, float_format="%.6g")
    else:
        print(f"  WARNING: {te} not found (run RNA_07) -> {FILES['e_te']} not rebuilt")
    # e (tpm): summed TPM per TE group and replicate (TPM is additive, so the family total does not depend on how
    #          multimapping reads are split between near-identical copies)
    tp = os.path.join(RNA_OUT, "IPO323_TPM_features.tsv")
    if os.path.exists(tp):
        x = pd.read_csv(tp, sep="\t")
        x = x[x.type != "gene"].copy()
        x["fam"] = x.feature.str.extract(r"FAMILY[_-](\d+)")[0]
        cols = [c for c in x.columns if c.startswith("TPM_IPO323_")]
        x[["feature", "group", "fam", "length", "fh_set", "expressed_cpm"] + cols].to_csv(
            src("e_tpm"), sep="\t", index=False, float_format="%.6g")
    else:
        print(f"  WARNING: {tp} not found (run RNA_03) -> {FILES['e_tpm']} not rebuilt")
    # f: family-level TEcount TPM (RNA_05), one row per TE family, with the number of copies that pass the CPM
    #    rule (RNA_03) as n.  Family level because TElocal truncates copy counts, so summing them loses the
    #    fractional assignment of reads shared by near-identical copies.
    ft = os.path.join(RNA_OUT, "IPO323_TEcount_TPM.tsv")
    if os.path.exists(ft):
        x = pd.read_csv(ft, sep="\t")
        x = x[x.type == "TE"].copy()
        x["fam"] = x.feature.str.extract(r"FAMILY[_-](\d+)")[0]
        x["n_expressed"] = 0
        if os.path.exists(tp):                      # copies at >= 1 CPM in >= 2/3 reps, either genotype (RNA_03)
            c_ = pd.read_csv(tp, sep="\t")
            c_ = c_[c_.type == "TE"].copy()
            c_["famid"] = c_.feature.str.split(":").str[2]
            n_ = c_.groupby("famid").expressed_cpm.apply(lambda s: (s.astype(str).str.lower() == "true").sum())
            x["n_expressed"] = x.feature.map(n_).fillna(0).astype(int)
        cols = [c for c in x.columns if c.startswith("TPM_IPO323_")]
        x[["feature", "group", "fam", "length", "copies", "n_expressed"] + cols].to_csv(
            src("f_tpm"), sep="\t", index=False, float_format="%.6g")
    else:
        print(f"  WARNING: {ft} not found (run RNA_05) -> {FILES['f_tpm']} not rebuilt")
    # i (scatter): every passenger copy with 5mC data — expression in each genotype and the methylation change
    ce = os.path.join(RNA_OUT, "IPO323_TE_copies_expression.tsv")
    if os.path.exists(ce):
        t = pd.read_csv(ce, sep="\t", dtype={"family": str})
        cw = [f"cpm_WT_R{i}" for i in (1, 2, 3)]
        cd = [f"cpm_+dim2_R{i}" for i in (1, 2, 3)]
        if not set(cd) <= set(t.columns):                     # column spelling of the +dim2 replicates
            cd = [c for c in (f"cpm_dim2_R{i}" for i in (1, 2, 3)) if c in t.columns]
        t = t[(t.group == "passenger") & t.delta5mC.notna()].copy()
        t["cpm_WT"] = t[cw].mean(axis=1)
        t["cpm_dim2"] = t[cd].mean(axis=1) if cd else np.nan
        t[["copy", "Chr", "Start", "End", "Length", "family", "cpm_WT", "cpm_dim2", "expressed_WT",
           "expressed_dim2", "meth_WT", "meth_dim2", "delta5mC", "log2FC_shrunk",
           "padj"]].to_csv(src("g_pass"), sep="\t", index=False, float_format="%.5g")
    else:
        print(f"  WARNING: {ce} not found (run RNA_02) -> {FILES['g_pass']} not rebuilt")
    # g / h: Δ5mC of every pilot and passenger copy, plus an other-TE control matched on length and CpG density
    #        (selection and matching in RNA_02 -> IPO323_groups_5mC_matched.tsv)
    f5 = os.path.join(RNA_OUT, "IPO323_groups_5mC_matched.tsv")
    if os.path.exists(f5):
        pd.read_csv(f5, sep="\t", dtype={"fam": str}).to_csv(src("all5mC"), sep="\t", index=False, float_format="%.5g")
    else:
        print(f"  WARNING: {f5} not found (run RNA_02) -> {FILES['all5mC']} not rebuilt")
    # extra: 5mC classes of the expressed passenger copies (RNA_02 passenger_5mC_class)
    if os.path.exists(ce):
        q = pd.read_csv(ce, sep="\t", dtype={"family": str})
        q = q[q.passenger_5mC_class.isin(I_CLUST_NAMES)].copy()
        q["cpm_WT"] = q[[f"cpm_WT_R{i}" for i in (1, 2, 3)]].mean(axis=1)
        q["cpm_dim2"] = q[[f"cpm_+dim2_R{i}" for i in (1, 2, 3)]].mean(axis=1)
        q[["copy", "Chr", "Start", "End", "Length", "family", "cpm_WT", "cpm_dim2", "expressed_WT", "expressed_dim2",
           "meth_WT", "meth_dim2", "delta5mC", "log2FC_shrunk", "passenger_5mC_class"]].to_csv(
            src("clust"), sep="\t", index=False, float_format="%.5g")
    print(f"Source data -> {SRC}")


# =====================================================================================================
# 2. panels (each reads only its own source-data file(s))
# =====================================================================================================
def _missing(fig, key):
    fig.text(0.5, 0.5, f"{FILES[key]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def _ok(fig, *keys):
    for k in keys:
        if not os.path.exists(src(k)):
            _missing(fig, k)
            return False
    return True


def _pfmt(p):
    if not np.isfinite(p):
        return ""
    return f"P = {p:.1e}" if p < 0.001 else f"P = {p:.3f}"


def panel_a(fig):
    if not _ok(fig, "a"):
        return
    d = pd.read_csv(src("a"), sep="\t").groupby("family_shown").n.sum()
    d = d.reindex([f for f in FAM_SHOWN + ["other"] if f in d.index])
    ax = fig.add_axes([0.02, 0.2, 0.96, 0.7])
    w, _ = ax.pie(d.values, colors=[style.FAMILY_COLORS[f] for f in d.index], startangle=A_START, counterclock=False,
                  wedgeprops={"linewidth": 0.5, "edgecolor": "black"})
    tot = d.sum()
    outside = []
    for wedge, (f, n) in zip(w, d.items()):
        ang = np.deg2rad((wedge.theta1 + wedge.theta2) / 2)
        if n / tot >= A_MIN_INSIDE:
            ax.text(0.65 * np.cos(ang), 0.65 * np.sin(ang), f"{n}", ha="center", va="center", fontsize=FS_S,
                    color="black")
        else:
            outside.append((np.sin(ang), np.cos(ang), n))
    prev = {1: np.inf, -1: np.inf}                                     # per side: last label y (top -> bottom)
    for ye, xe, n in sorted(outside, reverse=True):                   # outside, with leader lines, no crossing
        side = 1 if xe >= 0 else -1
        yt = min(1.1 * ye, prev[side] - 0.16)
        prev[side] = yt
        xt = 1.3 * side
        ax.plot([xe, 1.12 * xe, xt * 0.93], [ye, yt, yt], color="black", lw=0.4)
        ax.text(xt, yt, f"{n}", ha="left" if side > 0 else "right", va="center", fontsize=FS_S, color="black")
    ax.set_xlim(-1.6, 1.6)
    ax.set_ylim(-1.35, 1.35)
    ax.set_title(f"new insertions, IPO323 WT (n = {tot})", fontsize=FS_S, pad=2)
    fig.legend(handles=[Patch(color=style.FAMILY_COLORS[f], label=f) for f in d.index], loc="lower center",
               ncol=3, frameon=False, fontsize=FS_XS, handlelength=1, columnspacing=0.8, bbox_to_anchor=(0.5, 0.0))


def _length_panel(fig, relative, hide_x=False):
    """insertion length per family: dots = unique insertions, bar = median, number on top = copies.
    relative=True -> % of the family consensus (dashed line at 100 %); False -> length in bp (log scale)."""
    if not _ok(fig, "b"):
        return
    d = pd.read_csv(src("b"), sep="\t")
    cats = [f for f in FAM_SHOWN + (["other"] if B_SHOW_OTHER else []) if (d.family_shown == f).any()]
    col = "pct_of_consensus" if relative else "length"
    if relative and not ("pct_of_consensus" in d.columns and d.pct_of_consensus.notna().any()):
        return _missing(fig, "b")
    ax = fig.add_axes([0.30, 0.14 if hide_x else 0.34, 0.66, 0.74 if hide_x else 0.54])
    rng = np.random.default_rng(1)
    if relative:
        ax.axhline(100, color="black", lw=0.5, ls="--")
    for i, f in enumerate(cats):
        v = d.loc[d.family_shown == f, col].dropna().to_numpy()
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=4, color=style.FAMILY_COLORS[f], lw=0, alpha=0.8)
        ax.hlines(np.median(v), i - 0.32, i + 0.32, color="black", lw=0.8)
        ax.text(i, 1.02, f"{len(v)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS)
    if relative:
        ax.set_ylabel("length (% of consensus)")
        ax.set_ylim(0, max(110, np.nanmax(d[col]) * 1.05))
    else:
        ax.set_yscale("log")
        ax.set_ylabel("length (bp)")
    if hide_x:
        ax.set_xticks(range(len(cats)), [""] * len(cats))
    else:
        ax.set_xticks(range(len(cats)), cats, rotation=40, ha="right")
    ax.set_xlim(-0.6, len(cats) - 0.4)
    _clean(ax)


def panel_pct_consensus(fig):                 # page panel c (stacked on top of d: the family labels are d's)
    _length_panel(fig, relative=True, hide_x=True)


def panel_length_bp(fig):         # page panel d
    _length_panel(fig, relative=False)


def identity_cmap():
    """identity colour scale of c (pale green at C_VMIN -> dark green at 100 %), also used for the bars in d."""
    return LinearSegmentedColormap.from_list("ident", [C_LOW, style.sig(14), style.sig(13), C_DARK])


def panel_identity(fig):          # page panel b
    if not _ok(fig, "c", "c_ann"):
        return
    M = pd.read_csv(src("c"), sep="\t", index_col=0)
    ann = pd.read_csv(src("c_ann"), sep="\t").set_index("id").loc[M.index]
    n = len(M)
    x0, y0_, w_, h_ = 0.14, 0.06, 0.52, 0.74
    ax = fig.add_axes([x0, y0_, w_, h_])
    axf = fig.add_axes([x0, y0_ + h_ + 0.01, w_, 0.04])            # family (top)
    axl = fig.add_axes([x0 - 0.045, y0_, 0.035, h_])                # family (left)
    axg = fig.add_axes([x0, y0_ + h_ + 0.06, w_, 0.025])            # sequence group (top)
    cmap = identity_cmap()
    cmap.set_bad(C_NAN)
    im = ax.imshow(np.ma.masked_invalid(M.to_numpy(float)), cmap=cmap, vmin=C_VMIN, vmax=100, aspect="auto",
                   interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(f"{n} insertions (UPGMA order)", fontsize=FS_S)
    fams = [f for f in FAM_SHOWN + ["other"] if (ann.family_shown == f).any()]
    fcode = ann.family_shown.map({f: i for i, f in enumerate(fams)}).to_numpy()
    fcmap = ListedColormap([style.FAMILY_COLORS[f] for f in fams])
    axf.imshow(fcode[None, :], cmap=fcmap, aspect="auto", interpolation="nearest", vmin=0, vmax=max(len(fams) - 1, 1))
    axl.imshow(fcode[:, None], cmap=fcmap, aspect="auto", interpolation="nearest", vmin=0, vmax=max(len(fams) - 1, 1))
    grp = ann.seq_group.where(ann.seq_group.str.match(r"G\d+$"), "none")
    top = [g for g in grp.value_counts().index if g != "none"][:C_N_GROUPS]
    gpal = [style.sig(i) for i in (5, 7, 1, 11, 8, 4, 6)] + ["#5e5e5e"]   # not the family / genotype colours
    gcol = {g: gpal[i % len(gpal)] for i, g in enumerate(top)}
    gcode = grp.map(lambda g: top.index(g) + 2 if g in top else (1 if g != "none" else 0)).to_numpy()[None, :]
    axg.imshow(gcode, cmap=ListedColormap(["#ffffff", "#bdbdbd"] + [gcol[g] for g in top]), aspect="auto",
               interpolation="nearest", vmin=0, vmax=len(top) + 1)
    for a_ in (axf, axl, axg):
        a_.set_xticks([]); a_.set_yticks([])
        for sp in a_.spines.values():
            sp.set_linewidth(0.3)
    axf.text(-0.1, 0.5, "family", transform=axf.transAxes, ha="right", va="center", fontsize=FS_XS)
    axg.text(-0.1, 0.5, "group", transform=axg.transAxes, ha="right", va="center", fontsize=FS_XS)
    cax = fig.add_axes([0.71, 0.66, 0.025, 0.2])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("identity (%)", fontsize=FS_XS)
    cb.ax.tick_params(labelsize=FS_XS)
    leg_kw = dict(frameon=False, fontsize=FS_XS, handlelength=0.9, title_fontsize=FS_XS, loc="upper left",
                  borderaxespad=0, labelspacing=0.25)
    fig.legend(handles=[Patch(color=style.FAMILY_COLORS[f], label=f) for f in fams] +
                       [Patch(color=C_NAN, label="not aligned")], title="family", bbox_to_anchor=(0.71, 0.6), **leg_kw)
    other = (grp != "none").sum() - grp.isin(top).sum()
    fig.legend(handles=[Patch(color=gcol[g], label=g) for g in top] +
                       ([Patch(color="#bdbdbd", label="other groups")] if other else []),
               title="group (≥ 99 %)", bbox_to_anchor=(0.71, 0.29), ncol=2, columnspacing=0.6, **leg_kw)


def panel_structure(fig):         # page panel e
    if not _ok(fig, "d", "d_hits"):
        return
    st = pd.read_csv(src("d"), sep="\t")
    h = pd.read_csv(src("d_hits"), sep="\t")
    L = int(st.end_nt.max())
    ax = fig.add_axes([0.03, 0.2, 0.76, 0.7])
    if "active_group" not in h.columns:
        h["active_group"] = False
    h["active_group"] = h.active_group.astype(str).str.lower() == "true"
    act = h[h.active_group]
    gl = h[~h.active_group].drop_duplicates("seq_group").sort_values(["n", "seq_group"], ascending=[False, True])
    gl = gl.seq_group.tolist()
    groups = act.seq_group.tolist() + (gl if D_N_GROUPS is None else gl[:D_N_GROUPS])
    y0 = len(groups) * D_ROW_STEP + 1.35
    id_cmap, id_norm = identity_cmap(), matplotlib.colors.Normalize(C_VMIN, 100)
    tail = st[st.type == "3' tail"]
    t0, t1 = (int(tail.start_nt.iloc[0]), int(tail.end_nt.iloc[0])) if len(tail) else (None, None)
    pilot_col = style.FAMILY_COLORS["fam_1058"]
    # element: backbone behind the ORF boxes (zorder), ORFs, domains, motifs
    ax.plot([0, L], [y0, y0], color="black", lw=0.8, zorder=0.5)
    for r in st[st.type == "ORF"].itertuples():
        ax.add_patch(Rectangle((r.start_nt, y0 - 0.32), r.end_nt - r.start_nt, 0.64, fc="#f2f2f2", ec="black", lw=0.6,
                               zorder=1))
        ax.text((r.start_nt + r.end_nt) / 2, y0 + 0.45, f"{r.feature} ({int(r.aa_end)} aa)", ha="center",
                va="bottom", fontsize=FS_XS)
    for r in st[st.type == "domain"].itertuples():
        key = "EN" if ("EN" in r.feature or "ERT" in r.feature) else ("RT" if "RT" in r.feature else None)
        col = D_DOMAIN_COLORS.get(key, style.sig(9))
        ax.add_patch(Rectangle((r.start_nt, y0 - 0.32), r.end_nt - r.start_nt, 0.64, fc=col, ec="none", zorder=2))
        ax.text((r.start_nt + r.end_nt) / 2, y0, key or r.feature, ha="center", va="center", fontsize=FS_XS,
                color="white", zorder=3)
    for r in st[st.type == "motif"].itertuples():
        ax.plot([r.start_nt] * 2, [y0 - 0.45, y0 + 0.45], color=D_MOTIF_COLOR, lw=0.8, zorder=3)
        ax.text(r.start_nt, y0 - 0.55, r.feature, ha="center", va="top", fontsize=FS_XS, color=D_MOTIF_COLOR)
    # start (ATG) and stop codons; a junction where the next ATG overlaps the previous stop gets one label
    jn = st[st.type == "junction"]
    in_jn = lambda x: any(a <= x <= b for a, b in zip(jn.start_nt, jn.end_nt))
    for r in st[st.type == "start codon"].itertuples():
        ax.plot([r.start_nt] * 2, [y0 - 0.32, y0 + 0.32], color=D_START_COLOR, lw=0.7, zorder=4)
        ax.scatter(r.start_nt, y0 + 0.32, marker=">", s=9, color=D_START_COLOR, lw=0, zorder=5)
        if not in_jn(r.start_nt):
            ax.text(r.start_nt, y0 - 0.55, f"{r.detail} {int(r.start_nt)}", ha="center", va="top",
                    fontsize=FS_XS, color=D_START_COLOR)
    for r in st[st.type == "stop codon"].itertuples():
        ax.plot([r.end_nt] * 2, [y0 - 0.38, y0 + 0.38], color=D_STOP_COLOR, lw=1.1, zorder=4)
        if not in_jn(r.end_nt):
            ax.text(r.end_nt, y0 - 0.55, f"{r.detail} {int(r.end_nt)}", ha="center", va="top", fontsize=FS_XS,
                    color=D_STOP_COLOR)
    for r in jn.itertuples():
        motif = str(r.detail).split(":")[0]
        ax.text((r.start_nt + r.end_nt) / 2, y0 - 0.55, f"ATG|TAG: {motif} {int(r.start_nt)}-{int(r.end_nt)}",
                ha="center", va="top", fontsize=FS_XS, color="black")
    # groups: whole representative (outline, placed by its aligned 3' end) and the aligned stretch (filled)
    ys = {}
    for i, g in enumerate(groups):
        y = (len(groups) - i - 1) * D_ROW_STEP + 0.3
        ys[g] = y
        d = h[h.seq_group == g]
        r0 = d.sort_values("aligned_bp", ascending=False).iloc[0]
        fams = re.sub(r" \(\d+\)", "", str(r0.families)).replace("; ", ", ")
        main_fam = fams.split(", ")[0] if fams else "fam_1058"
        col = style.FAMILY_COLORS.get(fam_short(main_fam), style.FAMILY_COLORS["other"])
        off = r0.fam1058_end - r0.q_end                       # representative coordinates -> element coordinates
        s0, s1 = off + 1, off + r0.rep_len
        ax.add_patch(Rectangle((max(s0, 0), y - D_BAR_H / 2), min(s1, L) - max(s0, 0), D_BAR_H, fc="white",
                               ec=col, lw=0.5, zorder=1))
        if r0.active_group:                                   # pilot: only the 3' tail shared with the passengers
            if t0 is not None:
                ax.add_patch(Rectangle((t0, y - D_BAR_H / 2), t1 - t0, D_BAR_H, fc=pilot_col, ec="none", zorder=2))
        else:
            for r in d.itertuples():
                ax.add_patch(Rectangle((r.fam1058_start, y - D_BAR_H / 2), r.fam1058_end - r.fam1058_start, D_BAR_H,
                                       fc=id_cmap(id_norm(r.identity)), ec="none", zorder=2))
        ax.text(L * 1.015, y, g, ha="left", va="center", fontsize=FS_XS, clip_on=False,
                fontweight="bold" if r0.active_group else "normal")

    def bracket(ya, yb, label, color):
        xb = L * 1.075
        ax.plot([xb - L * 0.01, xb, xb, xb - L * 0.01], [ya, ya, yb, yb], color=color, lw=0.7, clip_on=False)
        ax.text(xb + L * 0.015, (ya + yb) / 2, label, ha="left", va="center", fontsize=FS_S, color=color,
                clip_on=False)
    pas = [g for g in groups if g not in set(act.seq_group)]
    if pas:
        bracket(min(ys[g] for g in pas) - D_BAR_H / 2, max(ys[g] for g in pas) + D_BAR_H / 2, "passengers",
                style.RNA_GROUP_COLORS["passenger"])
    if len(act):
        bracket(ys[act.seq_group.iloc[0]] - D_BAR_H / 2, y0 + 0.9, "pilot", pilot_col)
    fig.legend(handles=[Patch(fc=id_cmap(0.6), label="aligned to the active copy (colour = identity)"),
                        Patch(fc="white", ec="grey", lw=0.5, label="not aligned (outline = family)")],
               loc="lower right", bbox_to_anchor=(0.995, 0.0), ncol=1, frameon=False, fontsize=FS_XS,
               handlelength=1.2)
    cax = fig.add_axes([0.42, 0.05, 0.12, 0.025])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=id_norm, cmap=id_cmap), cax=cax, orientation="horizontal")
    cb.set_label("identity (%)", fontsize=FS_XS, labelpad=1)
    cb.ax.xaxis.set_label_position("top")
    cb.ax.tick_params(labelsize=FS_XS, length=1.5, pad=1)
    ax.set_xlim(-L * 0.01, L * 1.01)
    ax.set_ylim(0, y0 + 1.1)
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_xlabel("position on the active fam_1058 copy (bp)", fontsize=FS_S, labelpad=1)
    ax.xaxis.set_label_coords(0.2, -0.12)


def panel_e(fig, style_=None):
    if (style_ or E_STYLE) == "venn":
        return panel_e_venn(fig)
    if (style_ or E_STYLE) == "stack":
        return panel_e_stack(fig)
    if (style_ or E_STYLE) == "cpm":
        return panel_e_cpm(fig)
    if (style_ or E_STYLE) == "split":
        return panel_e_split(fig)
    if (style_ or E_STYLE) == "tpm":
        return panel_e_tpm(fig)
    if (style_ or E_STYLE) == "family":
        return panel_e_family(fig)
    if not _ok(fig, "e"):
        return
    d = pd.read_csv(src("e"), sep="\t", dtype={"family": str})
    if "level" not in d.columns:
        fig.text(0.5, 0.5, f"{FILES['e']} is from an older RNA_02 run:\nrerun RNA_02 and then Fig2.py (no --panel)",
                 ha="center", va="center", fontsize=FS_S, color="grey")
        return
    d = d[d.level == "group"]
    cpm_col = next(c for c in d.columns if c.startswith("cpm") and c.endswith("_expressed"))
    cpm_lab = "≥ " + cpm_col[3:].replace("_expressed", "") + " CPM, in min"
    layers = [("max_expressed", 0.3, "max (all alignments)"), ("min_expressed", 0.6, "min (unique reads)"),
              (cpm_col, 1.0, cpm_lab)]
    w = 0.36
    ax = fig.add_axes([0.16, 0.2, 0.8, 0.64])
    ymax = d.loc[d.family.isin(E_GROUPS), "copies"].max() * 1.08
    for k, grp in enumerate(E_GROUPS):
        for j0, g in enumerate(["WT", "+dim2"]):
            j = k + (j0 - 0.5) * (w + 0.12)
            r = d[(d.family == grp) & (d.genotype == g)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.bar(j, r.copies, w, facecolor="none", edgecolor=style.RNA_GROUP_COLORS[grp], lw=0.7)
            for col, a, _ in layers:
                ax.bar(j, r[col], w, color=style.RNA_GROUP_COLORS[grp], alpha=a, lw=0)
            # numbers right of the bar, pushed apart where levels are close
            vals = sorted([(r.copies, f"{int(r.copies)}")] + [(r[c], f"{int(r[c])}") for c, _, _ in layers])
            ys, gap = [], 0.06 * ymax
            for v, _ in vals:
                ys.append(max(v, ys[-1] + gap) if ys else v)
            for (v, t), y in zip(vals, ys):
                ax.text(j + w / 2 + 0.04, y, t, ha="left", va="center", fontsize=FS_XS)
            ax.text(j, -0.03 * ymax, g, ha="center", va="top", fontsize=FS_XS, color=GENO_COLORS[g])
    ax.set_xticks(range(len(E_GROUPS)), [E_TITLES[g] for g in E_GROUPS])
    ax.tick_params(axis="x", length=0, pad=9)
    ax.set_xlim(-0.6, len(E_GROUPS) - 0.25)
    ax.set_ylim(0, ymax)
    ax.set_ylabel("copies")
    _clean(ax)
    fig.legend(handles=[Patch(facecolor="none", edgecolor="grey", lw=0.7, label="all copies")] +
                       [Patch(color="grey", alpha=a, label=lab) for _, a, lab in layers],
               loc="upper center", ncol=2, frameon=False, fontsize=FS_XS, handlelength=0.9, columnspacing=0.8,
               bbox_to_anchor=(0.5, 1.0))


def _venn_layout():
    """3-circle layout (centres, radius) and label position of each of the 7 regions (min, max, cpm membership)."""
    cen = {"min": (-0.55, 0.32), "max": (0.55, 0.32), "cpm": (0.0, -0.62)}
    r = 1.0
    xx, yy = np.meshgrid(np.linspace(-2, 2, 401), np.linspace(-2, 2, 401))
    inside = {k: (xx - x) ** 2 + (yy - y) ** 2 <= r ** 2 for k, (x, y) in cen.items()}
    pos = {}
    for a in (True, False):
        for b in (True, False):
            for c in (True, False):
                if not (a or b or c):
                    continue
                m = (inside["min"] == a) & (inside["max"] == b) & (inside["cpm"] == c)
                pos[(a, b, c)] = (xx[m].mean(), yy[m].mean())
    return cen, r, pos


def panel_e_venn(fig):
    if not _ok(fig, "e_venn"):
        return
    d = pd.read_csv(src("e_venn"), sep="\t")
    d = d[d.level == "group"]
    cpm_col = next(c for c in d.columns if c.startswith("cpm"))
    cen, r, pos = _venn_layout()
    names = {"min": "min (unique)", "max": "max (all)", "cpm": "≥ " + cpm_col[3:] + " CPM"}
    for i, grp in enumerate(E_GROUPS):
        for j, g in enumerate(["WT", "+dim2"]):
            ax = fig.add_axes([0.02 + j * 0.49, 0.53 - i * 0.44, 0.47, 0.41])
            x = d[(d.family == grp) & (d.genotype == g)]
            for k, (cx, cy) in cen.items():
                ax.add_patch(plt.Circle((cx, cy), r, facecolor=E_VENN_COLORS[k], alpha=0.18, edgecolor=E_VENN_COLORS[k],
                                        lw=0.7))
            for (a, b, c), (px, py) in pos.items():
                n = int(x[(x["min"] == a) & (x["max"] == b) & (x[cpm_col] == c)].n.sum())
                ax.text(px, py, str(n), ha="center", va="center", fontsize=FS_XS,
                        color="black" if n else "#b0b0b0")
            none = int(x[~x["min"] & ~x["max"] & ~x[cpm_col]].n.sum())
            ax.text(-1.95, -1.55, f"none: {none}", ha="left", va="center", fontsize=FS_XS, color="grey")
            tot = int(x.copies.iloc[0]) if len(x) else 0
            ax.set_title(f"{E_TITLES[grp].splitlines()[0]} · {g} ({tot})", fontsize=FS_XS, pad=1,
                         color=GENO_COLORS[g])
            ax.set_xlim(-2.05, 2.05)
            ax.set_ylim(-1.75, 1.45)
            ax.set_aspect("equal")
            ax.axis("off")
    fig.legend(handles=[Patch(facecolor=E_VENN_COLORS[k], alpha=0.35, edgecolor=E_VENN_COLORS[k], label=names[k])
                        for k in ("min", "max", "cpm")], loc="lower center", ncol=3, frameon=False, fontsize=FS_XS,
               handlelength=0.9, columnspacing=1.0, bbox_to_anchor=(0.5, -0.01))


def _pilot_intact(grp, genotype):
    """expressed pilot copies with both ORFs intact (None if not the pilot / no source file)."""
    if grp != "pilot" or not os.path.exists(src("e_intact")):
        return None
    d = pd.read_csv(src("e_intact"), sep="\t")
    d = d[d.genotype == genotype]
    return int(d.expressed_intact.iloc[0]) if len(d) else None


def panel_e_cpm(fig):
    """% of copies at >= 1 CPM in >= 2/3 replicates (TElocal; the f-h rule), pilot vs passenger, WT vs +dim2."""
    if not _ok(fig, "e"):
        return
    d = pd.read_csv(src("e"), sep="\t", dtype={"family": str})
    if "level" not in d.columns:
        _missing(fig, "e")
        return
    d = d[d.level == "group"]
    c = next(x for x in d.columns if x.startswith("cpm") and x.endswith("_expressed"))
    thr = c[3:].replace("_expressed", "")
    ax = fig.add_axes([0.2, 0.24, 0.76, 0.62])
    w = 0.36
    top = 0
    for k, grp in enumerate(E_GROUPS):
        for j0, g in enumerate(["WT", "+dim2"]):
            r = d[(d.family == grp) & (d.genotype == g)]
            if r.empty:
                continue
            r = r.iloc[0]
            x = k + (j0 - 0.5) * (w + 0.06)
            pct = 100 * r[c] / r.copies
            top = max(top, pct)
            ax.bar(x, pct, w, color=style.RNA_GROUP_COLORS[grp], alpha=1.0 if g == "WT" else 0.5,
                   edgecolor=style.RNA_GROUP_COLORS[grp], lw=0.6)
            ni = _pilot_intact(grp, g)                 # of the expressed copies: both ORFs intact (hatched)
            if ni:
                p_in = 100 * ni / r.copies
                ax.bar(x, p_in, w, color="none", edgecolor="white", lw=0, hatch=E_INTACT_HATCH)
                ax.bar(x, p_in, w, color="none", edgecolor=style.RNA_GROUP_COLORS[grp], lw=0.6)
                ax.text(x, p_in / 2, str(ni), ha="center", va="center", fontsize=FS_XS, color="black")
            ax.text(x, pct, f"{int(r[c])}/{int(r.copies)}", ha="center", va="bottom", fontsize=FS_XS)
            ax.text(x, -1.5, g, ha="center", va="top", fontsize=FS_XS, color=GENO_COLORS[g],
                    transform=ax.transData)
    ax.set_xticks(range(len(E_GROUPS)), [E_TITLES[g] for g in E_GROUPS])
    ax.tick_params(axis="x", length=0, pad=9)
    ax.set_xlim(-0.6, len(E_GROUPS) - 0.4)
    ax.set_ylim(0, top * 1.18)
    ax.set_ylabel(f"copies ≥ {thr} CPM (%)")
    if os.path.exists(src("e_intact")):
        ax.legend(handles=[Patch(fc=style.RNA_GROUP_COLORS["pilot"], ec="white", hatch=E_INTACT_HATCH,
                                 label="of which both ORFs intact")],
                  loc="upper left", frameon=False, fontsize=FS_XS, handlelength=0.9, borderaxespad=0.1)
    _clean(ax)


def panel_e_split(fig):
    """pilot at family level (TEcount DESeq2, normalised counts per replicate) + passengers copy-level (% of copies
    at >= 1 CPM). Three pilot copies -- the ones with both ORFs intact -- are identical to each other and have no
    uniquely mapping read pairs, so for them the family-level count is the only measure that does not depend on how
    multimappers are assigned; the rest of the family is mappable (Supp Fig 6a)."""
    if not _ok(fig, "e", "e_te"):
        return
    te = pd.read_csv(src("e_te"), sep="\t")
    r = te[(te.run == E_TE_RUN) & (te.feature == E_TE_PILOT)]
    d = pd.read_csv(src("e"), sep="\t", dtype={"family": str})
    d = d[d.level == "group"]
    c = next(x for x in d.columns if x.startswith("cpm") and x.endswith("_expressed"))
    thr = c[3:].replace("_expressed", "")
    col = style.RNA_GROUP_COLORS["pilot"]

    # ---- left: pilot, family-level normalised counts
    axl = fig.add_axes([0.21, 0.22, 0.24, 0.6])
    if len(r):
        r = r.iloc[0]
        vals = {g: [float(r[f"IPO323_{k}_parent_R{i}"]) for i in (1, 2, 3)]
                for g, k in (("WT", "WT"), ("+dim2", "dim2"))}
        for j, g in enumerate(["WT", "+dim2"]):
            v = vals[g]
            axl.bar(j, np.mean(v), 0.6, color=col, alpha=1.0 if g == "WT" else 0.5, edgecolor=col, lw=0.6)
            axl.scatter([j] * 3, v, s=5, color="black", lw=0, zorder=3)
            axl.text(j, -0.03, g, transform=axl.get_xaxis_transform(), ha="center", va="top", fontsize=FS_XS,
                     color=GENO_COLORS[g])
        top = max(max(v) for v in vals.values())
        axl.text(0.5, top * 1.12, f"log2FC {r.log2FC_shrunk:.2f}\n{_pfmt(float(r.padj))}", ha="center", va="bottom",
                 fontsize=FS_XS)
        axl.set_ylim(0, top * 1.35)
    axl.set_xlim(-0.6, 1.6)
    axl.set_xticks([])
    axl.set_ylabel("pilot RNA\n(normalised counts)", fontsize=FS_S)
    axl.set_title("family level", fontsize=FS_S, pad=2)
    _clean(axl)

    # ---- right: passengers, copy level
    axr = fig.add_axes([0.69, 0.22, 0.27, 0.6])
    w, top = 0.36, 0
    rows = d[d.family == "passenger"]
    for j, g in enumerate(["WT", "+dim2"]):
        x = rows[rows.genotype == g]
        if x.empty:
            continue
        x = x.iloc[0]
        pct = 100 * x[c] / x.copies
        top = max(top, pct)
        axr.bar(j, pct, w, color=style.RNA_GROUP_COLORS["passenger"], alpha=1.0 if g == "WT" else 0.5,
                edgecolor=style.RNA_GROUP_COLORS["passenger"], lw=0.6)
        axr.text(j, pct, f"{int(x[c])}/{int(x.copies)}", ha="center", va="bottom", fontsize=FS_XS)
        axr.text(j, -0.03, g, transform=axr.get_xaxis_transform(), ha="center", va="top", fontsize=FS_XS,
                 color=GENO_COLORS[g])
    axr.set_xlim(-0.6, 1.6)
    axr.set_xticks([])
    axr.set_ylim(0, top * 1.35)
    axr.set_ylabel(f"passenger copies\n≥ {thr} CPM (%)", fontsize=FS_S)
    axr.set_title("copy level", fontsize=FS_S, pad=2)
    _clean(axr)


def _tpm_copies():
    """per-copy TPM (mean of 3 replicates) of the TE copies, restricted to the expressed set if E_TPM_EXPRESSED."""
    d = pd.read_csv(src("e_tpm"), sep="\t", dtype={"fam": str})
    if E_TPM_EXPRESSED:
        d = d[d.fh_set.astype(str).str.lower() == "true"]
    W = [f"TPM_IPO323_WT_parent_R{i}" for i in (1, 2, 3)]
    D = [f"TPM_IPO323_dim2_parent_R{i}" for i in (1, 2, 3)]
    d = d.assign(TPM_WT=d[W].mean(axis=1), TPM_dim2=d[D].mean(axis=1))
    return d, W, D


def panel_e_tpm(fig):
    """one panel per TE group: TPM per copy of the expressed copies, WT vs +dim2 (box = median and IQR, dots =
    copies, paired Wilcoxon). Three pilot copies are identical to each other, so their own values depend on how
    multimapping reads are split between them; the group median and the WT / +dim2 comparison do not."""
    if not _ok(fig, "e_tpm"):
        return
    from scipy import stats as st_
    d, _, _ = _tpm_copies()
    n = len(E_TPM_GROUPS)
    rng = np.random.default_rng(5)
    for k, grp in enumerate(E_TPM_GROUPS):
        slot = 0.86 / n
        ax = fig.add_axes([0.14 + k * slot + 0.05, 0.22, slot * 0.40, 0.58])
        x = d[d.group == grp]
        if x.empty:
            continue
        vals = [x.TPM_WT.to_numpy(float) + E_TPM_PSEUDO, x.TPM_dim2.to_numpy(float) + E_TPM_PSEUDO]
        col = style.RNA_GROUP_COLORS.get(grp, "#9a9a9a")
        for j, (g, v) in enumerate(zip(["WT", "+dim2"], vals)):
            ax.boxplot(v, positions=[j], widths=0.55, showfliers=False, patch_artist=True,
                       boxprops={"facecolor": col, "alpha": 1.0 if g == "WT" else 0.45, "lw": 0.5},
                       medianprops={"color": "black", "lw": 0.8}, whiskerprops={"lw": 0.5},
                       capprops={"lw": 0.5})
            ax.scatter(j + rng.uniform(-0.17, 0.17, len(v)), v, s=3, color="black", lw=0, alpha=0.6, zorder=3)
            ax.text(j, -0.03, g, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=FS_XS,
                    color=GENO_COLORS[g])
        pv = st_.wilcoxon(x.TPM_WT, x.TPM_dim2).pvalue if len(x) > 5 else np.nan
        ax.set_yscale("log")
        allv = np.concatenate(vals)
        ax.set_ylim(allv.min() / 1.6, allv.max() * 6)          # headroom for the ratio / P label
        ax.text(0.5, 0.99, f"×{x.TPM_dim2.sum() / max(x.TPM_WT.sum(), 1e-9):.2f}\n{_pfmt(pv)}",
                transform=ax.transAxes, ha="center", va="top", fontsize=FS_XS)
        ax.set_xlim(-0.6, 1.6)
        ax.set_xticks([])
        ax.set_ylabel("TPM per copy", fontsize=FS_S)
        ax.set_title(f"{grp}\n({len(x)} expressed copies)", fontsize=FS_S, pad=3)
        _clean(ax)


def _deseq_te(key, level):
    """(log2FC_shrunk, padj) of a TE group / family from the TEcount DESeq2 table, or None."""
    if not os.path.exists(src("e_te")):
        return None
    t = pd.read_csv(src("e_te"), sep="\t")
    if level == "group":
        r = t[(t.run == "grouped") & (t.feature == key.replace(" ", "_"))]
    else:
        r = t[(t.run == "family") & (t.feature.astype(str).str.fullmatch(rf"\w*FAMILY[_-]{key}"))]
    return (float(r.log2FC_shrunk.iloc[0]), float(r.padj.iloc[0])) if len(r) else None


def panel_e_family_all(fig):
    """every TE family with at least one expressed copy, sorted by WT TPM: one row per genotype (same x order).
    Shows where the pilot sits among the TE families of the genome. Drawn page-wide (E_VERSION_SIZE)."""
    if not _ok(fig, "e_tpm"):
        return
    d, _, _ = _tpm_copies()
    d = d[d.fam.notna()]
    a = d.groupby("fam").agg(n=("fam", "size"), WT=("TPM_WT", "sum"), dim2=("TPM_dim2", "sum"))
    a = a.sort_values("WT", ascending=False)
    fams = list(a.index)
    cols = [style.RNA_GROUP_COLORS.get(E_FAM_GROUP.get(f, ""), "#c7c7c7") for f in fams]
    x = np.arange(len(fams))
    lo = max(min(a.WT.min(), a.dim2.min()), 1e-3)
    hi = a[["WT", "dim2"]].to_numpy().max()
    for k, (g, c_) in enumerate((("WT", "WT"), ("+dim2", "dim2"))):
        ax = fig.add_axes([0.07, 0.56 - k * 0.37, 0.91, 0.32])
        ax.bar(x, a[c_].clip(lower=lo), 0.8, color=cols, lw=0, alpha=1.0 if g == "WT" else 0.6)
        ax.set_yscale("log")
        ax.set_ylim(lo / 2, hi * 30)
        ax.set_xlim(-1, len(fams))
        ax.set_ylabel(f"TPM, {g}", fontsize=FS_S)
        if "1058" in a.index:
            i = fams.index("1058")
            ax.annotate(f"fam_1058 (rank {i + 1}/{len(fams)})", (i, a.loc["1058", c_]), xytext=(0, 12),
                        textcoords="offset points", ha="center", va="bottom", fontsize=FS_XS,
                        color=style.RNA_GROUP_COLORS["pilot"],
                        arrowprops=dict(arrowstyle="-", lw=0.5, color=style.RNA_GROUP_COLORS["pilot"]))
        ax.set_xticks([])
        _clean(ax)
    ax.set_xlabel(f"TE family, sorted by TPM in WT ({len(fams)} families with an expressed copy)", fontsize=FS_S,
                  labelpad=2)
    pas = [f for f in E_FAM_ORDER if f != "1058" and f in fams]
    fig.legend(handles=[Patch(fc=style.RNA_GROUP_COLORS["pilot"], label="pilot (fam_1058)"),
                        Patch(fc=style.RNA_GROUP_COLORS["passenger"],
                              label="passengers (fam_" + "/".join(pas) + "): ranks "
                                    + f"{min(fams.index(f) + 1 for f in pas)}-{max(fams.index(f) + 1 for f in pas)}"),
                        Patch(fc="#c7c7c7", label="other TE families")],
               loc="upper right", bbox_to_anchor=(0.99, 0.99), frameon=False, fontsize=FS_XS, handlelength=0.9)


def panel_e_family(fig):
    """TPM summed over the expressed copies of each TE group (or family), WT and +dim2 side by side, with the
    DESeq2 result (TEcount counts of the same group / family; log2FC shrunk, BH padj). The TPM ratio and the DESeq2
    log2FC are two views of the same change: x0.50 = log2FC -1."""
    if E_FAM_LEVEL == "all":
        return panel_e_family_all(fig)
    if not _ok(fig, "e_tpm"):
        return
    d, _, _ = _tpm_copies()
    if E_FAM_LEVEL == "group":
        keys = E_FAM_GROUP_ORDER
        sub = {k: d[d.group == k] for k in keys}
        labs = [E_TITLES.get(k, k).replace("\n", "\n") for k in keys]
        cols = {k: style.RNA_GROUP_COLORS.get(k, "#9a9a9a") for k in keys}
    else:
        keys = E_FAM_ORDER
        sub = {k: d[d.fam == k] for k in keys}
        labs = [f"fam_{k}" for k in keys]
        cols = {k: style.RNA_GROUP_COLORS.get(E_FAM_GROUP.get(k, ""), "#9a9a9a") for k in keys}
    ax = fig.add_axes([0.24, 0.3, 0.72, 0.52])
    w = 0.36
    for k_, key in enumerate(keys):
        x = sub[key]
        for j, (g, c_) in enumerate((("WT", "TPM_WT"), ("+dim2", "TPM_dim2"))):
            v = x[c_].sum()
            ax.bar(k_ + (j - 0.5) * (w + 0.04), max(v, E_TPM_PSEUDO), w, color=cols[key],
                   alpha=1.0 if g == "WT" else 0.45, edgecolor=cols[key], lw=0.6)
        de = _deseq_te(key, E_FAM_LEVEL)                   # DESeq2 on the TEcount counts of the same group/family
        lab = f"n = {len(x)}\n×{x.TPM_dim2.sum() / max(x.TPM_WT.sum(), 1e-9):.2f}"
        if de:
            lab += f"\nlog2FC {de[0]:.2f}\n{_pfmt(de[1]).replace('P =', 'padj')}"
        ax.text(k_, max(x.TPM_WT.sum(), x.TPM_dim2.sum()) * 1.3, lab, ha="center", va="bottom", fontsize=FS_XS)
    ax.set_yscale("log")
    ax.set_xticks(range(len(keys)), labs, fontsize=FS_XS)
    ax.set_ylabel("TPM (sum of the expressed copies)", fontsize=FS_S)
    ax.set_ylim(top=ax.get_ylim()[1] * 60)
    ax.legend(handles=[Patch(fc="#8a8a8a", label="WT"), Patch(fc="#8a8a8a", alpha=0.45, label="+dim2")],
              loc="upper left", frameon=False, fontsize=FS_XS, handlelength=0.9, borderaxespad=0.1)
    _clean(ax)


def panel_e_stack(fig):
    if not _ok(fig, "e_venn"):
        return
    d = pd.read_csv(src("e_venn"), sep="\t")
    d = d[d.level == "group"]
    c = next(x for x in d.columns if x.startswith("cpm"))
    cls = {"quantified": d["min"] & d[c], "min_low": d["min"] & ~d[c], "multi_cpm": ~d["min"] & d["max"] & d[c],
           "multi_low": ~d["min"] & d["max"] & ~d[c], "none": ~d["max"]}
    ax = fig.add_axes([0.27, 0.36, 0.68, 0.6])
    rows = [(grp, g) for grp in E_GROUPS for g in ["WT", "+dim2"]]
    ys = [i + (0.4 if i >= 2 else 0) for i in range(len(rows))][::-1]
    for y, (grp, g) in zip(ys, rows):
        x = d[(d.family == grp) & (d.genotype == g)]
        tot = int(x.copies.iloc[0]) if len(x) else 0
        left = 0.0
        for key, _, a in E_STACK:
            n = int(x.loc[cls[key][x.index], "n"].sum())
            w = 100 * n / tot if tot else 0
            if a is None:
                ax.barh(y, w, left=left, height=0.8, color=E_NONE_COLOR, lw=0)
            else:
                ax.barh(y, w, left=left, height=0.8, color=style.RNA_GROUP_COLORS[grp], alpha=a, lw=0)
            if n and w >= 4:
                ax.text(left + w / 2, y, str(n), ha="center", va="center", fontsize=FS_XS,
                        color="white" if key in ("quantified", "min_low") else "black")
            left += w
        ax.text(-1.5, y, f"{g} ({tot})", ha="right", va="center", fontsize=FS_XS, color=GENO_COLORS[g])
    for k, grp in enumerate(E_GROUPS):
        yc = np.mean(ys[2 * k:2 * k + 2])
        ax.text(-0.36, yc, E_TITLES[grp].replace("\n", " ").replace(" (", "\n("), transform=ax.get_yaxis_transform(),
                ha="center", va="center", fontsize=FS_XS, rotation=90)
    ax.set_xlim(0, 100)
    ax.set_yticks([])
    ax.set_xlabel("% of copies")
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.legend(handles=[Patch(color=E_NONE_COLOR if a is None else "#555555", alpha=1 if a is None else a, label=lab)
                        for _, lab, a in E_STACK], loc="lower center", ncol=2,
               frameon=False, fontsize=FS_XS, handlelength=0.9, columnspacing=0.8, bbox_to_anchor=(0.55, -0.01))


def panel_e_bars(fig):
    panel_e(fig, style_="bars")


def _group_panel(fig, var, ylabel):
    if not _ok(fig, "fgh", "fgh_tests"):
        return
    d = pd.read_csv(src("fgh"), sep="\t", dtype={"family": str})
    t = _main_tests(pd.read_csv(src("fgh_tests"), sep="\t"))
    ax = fig.add_axes([0.24, 0.22, 0.72, 0.6])
    rng = np.random.default_rng(2)
    for i, g in enumerate(FG_GROUPS):
        v = d.loc[d.group == g, var].dropna().to_numpy()
        if not len(v):
            continue
        ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, patch_artist=True,
                   boxprops={"facecolor": style.RNA_GROUP_COLORS[g], "alpha": 0.5, "lw": 0.5},
                   medianprops={"color": "black", "lw": 0.8}, whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=2 if g == "other TEs" else 4, lw=0, alpha=0.6,
                   color=style.RNA_GROUP_COLORS[g] if g != "other TEs" else "#8a8a8a", zorder=3)
        tt = t[(t.variable == var) & (t.comparison == f"{g} vs 0")]
        p = float(tt.P.iloc[0]) if len(tt) else np.nan
        ax.text(i, 1.0, f"n = {len(v)}\n{_pfmt(p)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=FS_XS)
    ax.axhline(0, color="grey", lw=0.5, ls=":")
    ax.set_xticks(range(len(FG_GROUPS)), FG_GROUPS, rotation=30, ha="right")
    ax.set_ylabel(ylabel)
    _clean(ax)


def panel_f(fig):
    _group_panel(fig, "log2FC_shrunk", "RNA log2FC (+dim2 / WT)")


def panel_passenger_clusters(fig):  # extra: 5mC classes of the expressed passenger copies
    """expressed passenger copies (expressed_WT or expressed_dim2, RNA_02) split by their methylation change:
    silenced = Δ5mC > 10 points, escaped = <= 10 points (RNA_02 PASSENGER_GAIN_PP). Expression in +dim2 against
    expression in WT (log, dashed = no change); the median Δ5mC of each class is printed."""
    if not _ok(fig, "clust"):
        return
    d = pd.read_csv(src("clust"), sep="\t")
    ax = fig.add_axes([0.24, 0.24, 0.70, 0.6])
    lim = (min(d.cpm_WT.min(), d.cpm_dim2.min()) * 0.5 + 1e-3, max(d.cpm_WT.max(), d.cpm_dim2.max()) * 2)
    ax.plot(lim, lim, color="grey", lw=0.5, ls="--", zorder=1)
    for name, col in zip(I_CLUST_NAMES, I_CLUST_COLORS):
        x = d[d.passenger_5mC_class == name]
        if x.empty:
            continue
        ax.scatter(x.cpm_WT + I_PSEUDO, x.cpm_dim2 + I_PSEUDO, s=6, color=col, lw=0.15, edgecolor="white",
                   zorder=3, label=f"{name} (n = {len(x)}; Δ5mC {x.delta5mC.median():+.0f})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("expression in WT (CPM)")
    ax.set_ylabel("expression in +dim2 (CPM)")
    ax.legend(loc="upper left", frameon=False, fontsize=FS_XS, handlelength=0.9, borderaxespad=0.1,
              labelspacing=0.3, handletextpad=0.4, markerscale=1.4)
    _clean(ax)


def panel_passenger_scatter(fig):   # page panel i
    """passenger copies (>= I_MIN_LEN bp, the h length cut) with a log2FC and a methylation change: the same axes as
    h, but passengers only and split by expression — grey = expressed in neither genotype, coloured = expressed in
    WT or in +dim2, line fitted to the expressed copies. Copies expressed in neither are left out of the fit
    because ashr shrinks their log2FC to ~0 whatever their methylation change."""
    if not _ok(fig, "g_pass"):
        return
    from scipy import stats as st_
    d = pd.read_csv(src("g_pass"), sep="\t")
    d = d[(d.Length >= I_MIN_LEN) & d.delta5mC.notna() & d.log2FC_shrunk.notna()].copy()
    tf = lambda s: s.astype(str).str.lower() == "true"
    d["expressed"] = tf(d.expressed_WT) | (tf(d.expressed_dim2) if "expressed_dim2" in d.columns else False)
    d["expressed_WT"] = d.expressed                  # downstream: "expressed" = in either genotype
    if not I_SHOW_SILENT:
        d = d[d.expressed_WT]
    col = style.RNA_GROUP_COLORS["passenger"]
    ax = fig.add_axes([0.22, 0.2, 0.74, 0.6])
    if I_SHOW_SILENT and (~d.expressed_WT).any():
        ax.scatter(d.delta5mC[~d.expressed_WT], d.log2FC_shrunk[~d.expressed_WT], s=4, color=I_SILENT, lw=0,
                   alpha=0.85, zorder=2)
    ex_ = d[d.expressed_WT]
    if I_COLOR_BY_CPM and len(ex_):
        nrm = matplotlib.colors.LogNorm(max(ex_.cpm_WT.min(), 0.1), ex_.cpm_WT.max())
        ax.scatter(ex_.delta5mC, ex_.log2FC_shrunk, s=7, c=ex_.cpm_WT, cmap=I_CMAP, norm=nrm, lw=0.15,
                   edgecolor="white", zorder=3)
        cax = fig.add_axes([0.42, 0.90, 0.4, 0.022])
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=nrm, cmap=I_CMAP), cax=cax, orientation="horizontal")
        cb.set_label("expression in WT (CPM)", fontsize=FS_XS, labelpad=1)
        cb.ax.xaxis.set_label_position("top")
        cb.ax.tick_params(labelsize=FS_XS, length=1.5, pad=1)
    else:
        ax.scatter(ex_.delta5mC, ex_.log2FC_shrunk, s=5, color=col, lw=0, alpha=0.85, zorder=3)
    e = d[d.expressed_WT]
    if len(e) > 5:                                     # fit on the expressed copies only
        xe, ye = e.delta5mC.to_numpy(float), e.log2FC_shrunk.to_numpy(float)
        b1, b0, _, _, _ = st_.linregress(xe, ye)            # OLS + 95 % confidence band of the fit, as in h
        xs = np.linspace(xe.min(), xe.max(), 200)
        n_ = len(xe)
        sd_ = np.sqrt(((ye - (b0 + b1 * xe)) ** 2).sum() / (n_ - 2))
        se = sd_ * np.sqrt(1 / n_ + (xs - xe.mean()) ** 2 / ((xe - xe.mean()) ** 2).sum())
        yf = b0 + b1 * xs
        ax.fill_between(xs, yf - st_.t.ppf(0.975, n_ - 2) * se, yf + st_.t.ppf(0.975, n_ - 2) * se,
                        color="black", alpha=0.12, lw=0, zorder=3.5)
        ax.plot(xs, yf, color="black", lw=0.9, zorder=4)
        r = st_.spearmanr(xe, ye)
        ax.text(0.03, 0.04, f"ρ = {r.statistic:.2f}\n{_pfmt(r.pvalue)}\nn = {len(e)}", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=FS_XS)
    ax.axhline(0, color="grey", lw=0.5, ls=":")
    ax.set_xlabel("Δ CpG methylation (%)")
    ax.set_ylabel("RNA log2FC (+dim2 / WT)")
    if I_SHOW_SILENT:
        ax.legend(handles=[Patch(fc=col, label=f"expressed ({int(d.expressed_WT.sum())})"),
                           Patch(fc=I_SILENT, label=f"expressed in neither ({int((~d.expressed_WT).sum())})")],
                  loc="upper right", frameon=False, fontsize=FS_XS, handlelength=0.8, borderaxespad=0.0,
                  labelspacing=0.3, handletextpad=0.4)
    elif not I_COLOR_BY_CPM:
        ax.set_title("expressed passenger copies", fontsize=FS_S, pad=3)
    _clean(ax)


def panel_delta_groups(fig):      # page panel h
    """Δ CpG methylation per copy (+dim2 − WT) for every pilot and passenger copy with 5mC data and a matched
    other-TE control (RNA_02 MATCH_* settings; the other TEs are far shorter on average, so an unmatched control is
    confounded by length). Box = median and IQR, dots = copies."""
    if not _ok(fig, "all5mC"):
        return
    from scipy import stats as st_
    d = pd.read_csv(src("all5mC"), sep="\t")
    ax = fig.add_axes([0.26, 0.26, 0.70, 0.56])
    rng = np.random.default_rng(4)
    for i, (grp, lab) in enumerate(G5_GROUPS):
        v = d.loc[d.group == grp, "delta5mC"].dropna().to_numpy(float)
        if not len(v):
            continue
        c_ = style.RNA_GROUP_COLORS.get(grp, "#9a9a9a")
        ax.boxplot(v, positions=[i], widths=0.6, showfliers=False, patch_artist=True,
                   boxprops={"facecolor": c_, "alpha": 0.45, "lw": 0.5}, medianprops={"color": "black", "lw": 0.9},
                   whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=2, color=c_, lw=0, alpha=0.55, zorder=3)
        ax.text(i, 1.01, f"{len(v)}\n{np.median(v):+.0f}", transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=FS_XS)
    ax.axhline(0, color="grey", lw=0.5, ls=":")
    ax.set_xticks(range(len(G5_GROUPS)), [l for _, l in G5_GROUPS], fontsize=FS_XS)
    ax.set_xlim(-0.6, len(G5_GROUPS) - 0.4)
    ax.set_ylabel("Δ CpG methylation (%)")
    _clean(ax)


def panel_delta_density(fig):     # extra (not on the page)
    """Ridgeline of the same Δ5mC values: one filled density per group, dashed line = median."""
    if not _ok(fig, "all5mC"):
        return
    from scipy import stats as st_
    d = pd.read_csv(src("all5mC"), sep="\t")
    ax = fig.add_axes([0.3, 0.24, 0.67, 0.66])
    grid = np.linspace(H5_XLIM[0], H5_XLIM[1], 400)
    vals = [d.loc[d.group == g, "delta5mC"].dropna().to_numpy(float) for g, _ in G5_GROUPS]
    dens = [st_.gaussian_kde(v, bw_method=H5_BW)(grid) if len(v) >= 3 else np.zeros_like(grid) for v in vals]
    scale = 1.0 / max(x.max() for x in dens)
    for i, ((grp, lab), v, y) in enumerate(zip(G5_GROUPS, vals, dens)):
        c_ = style.RNA_GROUP_COLORS.get(grp, "#9a9a9a")
        base = (len(G5_GROUPS) - 1 - i) * 1.0
        ax.fill_between(grid, base, base + y * scale, color=c_, alpha=0.55, lw=0)
        ax.plot(grid, base + y * scale, color=c_, lw=0.7)
        ax.plot([np.median(v)] * 2, [base, base + 0.92], color="black", lw=0.7, ls="--")
        ax.text(-0.02, base + 0.35, f"{lab}\n(n = {len(v)})", transform=ax.get_yaxis_transform(), ha="right",
                va="center", fontsize=FS_XS, color=c_)
    ax.set_xlim(*H5_XLIM)
    ax.set_ylim(-0.05, len(G5_GROUPS) * 1.0)
    ax.set_yticks([])
    ax.set_xlabel("Δ CpG methylation (%)")
    ax.spines[["top", "right", "left"]].set_visible(False)


def panel_meth_profile(fig):      # page panel g
    """CpG methylation along the pilot copies with a full ORF1 + ORF2 (I_PROFILE_SET), IPO323 WT vs +dim2; the ORF
    track below. The line is the mean over those copies per 25-bp bin; the PacBio methylation has one library per
    genotype, so there are no replicates here (unlike the RNA coverage of the earlier panel i, which is not
    shown)."""
    kb, kr = I_SET_KEYS[F_PROFILE_SET]
    if not _ok(fig, kb, kr):
        return
    d = pd.read_csv(src(kb), sep="\t")
    reg = pd.read_csv(src(kr), sep="\t")
    ax = fig.add_axes([0.17, 0.34, 0.80, 0.42])        # short plot area; legend goes above it
    axr = fig.add_axes([0.17, 0.19, 0.80, 0.08], sharex=ax)
    for g in ["WT", "+dim2"]:
        x = d[d.genotype == g].drop_duplicates("pos").set_index("pos").meth_mean.sort_index()
        n = int(d.loc[d.genotype == g, "n_copies"].max())
        ax.plot(x.index, x.rolling(I_SMOOTH_BINS, center=True, min_periods=1).mean(), color=GENO_COLORS[g],
                lw=F_LW, label=f"IPO323 {g} ({n} copies)")
    ax.set_ylabel("CpG methylation\n(5mC %)", fontsize=FS_S)
    ax.set_ylim(*I_METH_YLIM)
    ax.set_yticks([0, 50, 100])
    ax.tick_params(labelbottom=False)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, fontsize=FS_XS,
              handlelength=1.4, borderaxespad=0.0, columnspacing=1.2)
    _clean(ax)
    for r in reg.itertuples():
        ax.axvline(r.start, color="grey", lw=0.4, ls=":")
        orf = r.region.startswith("ORF")
        axr.add_patch(Rectangle((r.start, 0.15 if orf else 0.4), r.end - r.start, 0.7 if orf else 0.2,
                                fc="#f2f2f2" if orf else "black", ec="black", lw=0.5))
        if orf:
            axr.text((r.start + r.end) / 2, 0.5, r.region, ha="center", va="center", fontsize=FS_XS)
    axr.set_ylim(0, 1)
    axr.set_yticks([])
    axr.spines[["top", "right", "left"]].set_visible(False)
    axr.set_xlabel("position on the active fam_1058 copy (bp; copies aligned at the 3' end)", fontsize=FS_S)
    axr.set_xlim(0, float(reg.end.max()))


def _main_tests(t):
    """tests at the main CPM threshold (RNA_02 also writes sensitivity rows with a lower min_cpm)."""
    return t[t.min_cpm == t.min_cpm.max()] if "min_cpm" in t.columns else t


def panel_h(fig):
    if not _ok(fig, "fgh", "fgh_tests"):
        return
    d = pd.read_csv(src("fgh"), sep="\t", dtype={"family": str}).dropna(subset=["delta5mC", "log2FC_shrunk"])
    d = d[d.group.isin(H_GROUPS)]
    t = _main_tests(pd.read_csv(src("fgh_tests"), sep="\t"))
    ax = fig.add_axes([0.16, 0.2, 0.78, 0.7])
    for g in [x for x in H_GROUPS if x != "pilot"]:
        x = d[d.group == g]
        ax.scatter(x.delta5mC, x.log2FC_shrunk, s=H_POINT_SIZE, lw=0, alpha=0.6, zorder=2,
                   color=style.RNA_GROUP_COLORS[g] if g != "other TEs" else "#9a9a9a", label=f"{g} (n = {len(x)})")
    xv, yv = d.delta5mC.to_numpy(float), d.log2FC_shrunk.to_numpy(float)
    xs = np.linspace(xv.min(), xv.max(), 200)
    if H_FIT == "lowess":
        from statsmodels.nonparametric.smoothers_lowess import lowess
        fit = lowess(yv, xv, frac=H_LOWESS_FRAC, return_sorted=True)
        ax.plot(fit[:, 0], fit[:, 1], color="black", lw=0.9, zorder=3, label="LOWESS fit")
    else:                                                             # OLS with a 95 % confidence band
        from scipy import stats as st_
        b1, b0, _, _, _ = st_.linregress(xv, yv)
        n_ = len(xv)
        res = yv - (b0 + b1 * xv)
        s_ = np.sqrt((res ** 2).sum() / (n_ - 2))
        se = s_ * np.sqrt(1 / n_ + (xs - xv.mean()) ** 2 / ((xv - xv.mean()) ** 2).sum())
        tq = st_.t.ppf(0.975, n_ - 2)
        yf = b0 + b1 * xs
        ax.fill_between(xs, yf - tq * se, yf + tq * se, color="black", alpha=0.12, lw=0, zorder=2.5)
        ax.plot(xs, yf, color="black", lw=0.9, zorder=3, label="linear fit (95 % CI)")
    p = d[d.group == "pilot"]
    ax.scatter(p.delta5mC, p.log2FC_shrunk, marker="D", s=9, color=style.COL_PILOT_MARK, edgecolor="white", lw=0.3,
               zorder=4, label=f"pilot (n = {len(p)})")
    ax.axhline(0, color="grey", lw=0.5, ls=":")
    sp = t[t.test.str.startswith("Spearman") & (t.comparison == ("pilot + passenger" if "other TEs" not in H_GROUPS
                                                                 else "all copies of the set"))]
    if len(sp):
        ax.text(0.02, 0.98, f"ρ = {float(sp['median'].iloc[0]):.2f}, {_pfmt(float(sp.P.iloc[0]))}\nn = {len(d)}",
                transform=ax.transAxes, ha="left", va="top", fontsize=FS_XS)
    ax.set_xlabel("Δ CpG methylation (%)")
    ax.set_ylabel("RNA log2FC (+dim2 / WT)")
    ax.legend(loc="lower left", frameon=False, fontsize=FS_XS, handletextpad=0.2, borderaxespad=0.2, markerscale=1.5)
    _clean(ax)


def panel_i(fig, pset=None):
    kb, kr = I_SET_KEYS[pset or I_PROFILE_SET]
    if not _ok(fig, kb, kr):
        return
    d = pd.read_csv(src(kb), sep="\t")
    reg = pd.read_csv(src(kr), sep="\t")
    # 5mC track on top, RNA below; heights in the ratio I_TRACK_RATIO (5mC : RNA) within the same vertical space
    top, bot, gap = 0.82, 0.2, 0.03
    h_rna = (top - bot - gap) / (1 + I_TRACK_RATIO)
    ax = fig.add_axes([0.08, bot, 0.78, h_rna])
    axm = fig.add_axes([0.08, bot + h_rna + gap, 0.78, h_rna * I_TRACK_RATIO], sharex=ax)
    axr = fig.add_axes([0.08, 0.06, 0.78, 0.06], sharex=ax)
    for g in ["WT", "+dim2"]:
        w = d[d.genotype == g].pivot_table(index="pos", columns="replicate", values="coverage").sort_index()
        w = w.rolling(I_SMOOTH_BINS, center=True, min_periods=1).mean()
        ax.fill_between(w.index, w.min(axis=1), w.max(axis=1), color=GENO_COLORS[g], alpha=0.25, lw=0)
        n = int(d.loc[d.genotype == g, "n_copies"].max())
        ax.plot(w.index, w.mean(axis=1), color=GENO_COLORS[g], lw=0.9, label=f"IPO323 {g} ({n} copies)")
        if I_SHOW_UNIQUE.get(pset or I_PROFILE_SET, False) and "coverage_unique" in d.columns:               # unique reads only (dashed, mean of reps)
            u = d[d.genotype == g].pivot_table(index="pos", columns="replicate", values="coverage_unique").sort_index()
            u = u.rolling(I_SMOOTH_BINS, center=True, min_periods=1).mean()
            ax.plot(u.index, u.mean(axis=1), color=GENO_COLORS[g], lw=0.8, ls="--", label=f"IPO323 {g}, unique reads")
        if "meth_mean" in d.columns:
            m = d[d.genotype == g].drop_duplicates("pos").set_index("pos").meth_mean.sort_index()
            axm.plot(m.index, m.rolling(I_SMOOTH_BINS, center=True, min_periods=1).mean(), color=GENO_COLORS[g],
                     lw=0.8)
    ax.set_ylabel("RNA coverage\n(1/NH-weighted)")
    fig.legend(*ax.get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(0.995, 0.82), frameon=False,
               fontsize=FS_XS)
    for r in reg.itertuples():
        ax.axvline(r.start, color="grey", lw=0.4, ls=":")
        axm.axvline(r.start, color="grey", lw=0.4, ls=":")
        axm.text((r.start + r.end) / 2, 1.02, f"{r.region}\n+dim2/WT {r.dim2_over_WT:.2f}\n{_pfmt(r.welch_P_log2)}",
                transform=axm.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS_XS)
    ax.tick_params(labelbottom=False)
    _clean(ax)
    axm.set_ylabel("CpG methylation\n(5mC %)")
    axm.set_ylim(*I_METH_YLIM)
    axm.tick_params(labelbottom=False)
    _clean(axm)
    for r in reg.itertuples():
        orf = r.region.startswith("ORF")
        axr.add_patch(Rectangle((r.start, 0.15 if orf else 0.4), r.end - r.start, 0.7 if orf else 0.2,
                                fc="#f2f2f2" if orf else "black", ec="black", lw=0.5))
        if orf:
            axr.text((r.start + r.end) / 2, 0.5, r.region, ha="center", va="center", fontsize=FS_XS)
    axr.set_ylim(0, 1)
    axr.set_yticks([])
    axr.spines[["top", "right", "left"]].set_visible(False)
    axr.set_xlabel("position on the active fam_1058 copy (bp; copies aligned at the 3' end)", fontsize=FS_S)
    axr.set_xlim(0, float(reg.end.max()))


def panel_group_tpm(fig):           # earlier page panel f (pilot / passenger groups): not on the page
    """TPM summed over the expressed pilot / passenger copies, WT and +dim2, with the GROUPED TEcount DESeq2 result:
    the panel of Supp Fig 5 (SuppFig5.panel_d), drawn from the Fig 2 source data. The grouped DESeq2 run has only
    three features, so its dispersion is not shrunk across features and its padj is not a usable error rate -- the
    page uses panel_family_tpm instead, which reports the 333-feature family-level run."""
    import SuppFig5 as S5
    S5.SRC = SRC
    S5.FILES = dict(S5.FILES, ctpm=FILES["e_tpm"], te=FILES["e_te"])
    S5.panel_d(fig)


def panel_family_tpm(fig):          # page panel f
    """family-level TEcount TPM of each transposing family, WT and +dim2, with that family's
    DESeq2 result from the same family-level TEcount run (333 features; log2FC shrunk, two-sided Wald, BH padj).
    Bar colour = pilot / passenger, so the grouping of g-i stays readable while the test is per family."""
    if not _ok(fig, "f_tpm"):
        return
    d = pd.read_csv(src("f_tpm"), sep="\t", dtype={"fam": str})
    W_ = [f"TPM_IPO323_WT_parent_R{i}" for i in (1, 2, 3)]
    D_ = [f"TPM_IPO323_dim2_parent_R{i}" for i in (1, 2, 3)]
    d = d.assign(TPM_WT=d[W_].mean(axis=1), TPM_dim2=d[D_].mean(axis=1))
    ax = fig.add_axes([0.26, 0.26, 0.70, 0.48])
    w = 0.34
    tops = []
    for k_, key in enumerate(E_FAM_ORDER):
        x = d[d.fam == key]
        col = style.RNA_GROUP_COLORS.get(E_FAM_GROUP.get(key, ""), "#9a9a9a")
        for j, c_ in enumerate(("TPM_WT", "TPM_dim2")):
            ax.bar(k_ + (j - 0.5) * (w + 0.03), max(x[c_].sum(), E_TPM_PSEUDO), w, color=col,
                   alpha=1.0 if c_ == "TPM_WT" else 0.45, edgecolor=col, lw=0.6)
        top = max(x.TPM_WT.sum(), x.TPM_dim2.sum(), E_TPM_PSEUDO)
        tops.append(top)
        de = _deseq_te(key, "family")                 # family-level run, not the 3-feature grouped run
        lab = f"n = {int(x.n_expressed.sum())}\n×{x.TPM_dim2.sum() / max(x.TPM_WT.sum(), 1e-9):.2f}"
        if de:
            lab += f"\nlog2FC {de[0]:.2f}\n{_pfmt(de[1]).replace('P =', 'padj')}"
        ax.text(k_, top * 1.6, lab, ha="center", va="bottom", fontsize=FS_XS)
    ax.set_yscale("log")
    ax.set_xticks(range(len(E_FAM_ORDER)), [f"fam_{k}" for k in E_FAM_ORDER], fontsize=FS_XS)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(E_FAM_ORDER) - 0.4)
    ax.set_ylim(top=max(tops) * 120)
    ax.set_ylabel("family-level TPM (TEcount)", fontsize=FS_S)
    ax.legend(handles=[Patch(fc="#8a8a8a", label="WT"), Patch(fc="#8a8a8a", alpha=0.45, label="+dim2")],
              loc="upper left", frameon=False, fontsize=FS_XS, handlelength=0.9, borderaxespad=0.1)
    _clean(ax)
    # pilot / passenger brackets under the family labels, to match g-i
    for grp, keys in (("pilot", [k for k in E_FAM_ORDER if E_FAM_GROUP.get(k) == "pilot"]),
                      ("passengers", [k for k in E_FAM_ORDER if E_FAM_GROUP.get(k) == "passenger"])):
        if not keys:
            continue
        i0, i1 = E_FAM_ORDER.index(keys[0]), E_FAM_ORDER.index(keys[-1])
        c_ = style.RNA_GROUP_COLORS.get(grp.rstrip("s"), "#9a9a9a")
        ax.plot([i0 - 0.3, i0 - 0.3, i1 + 0.3, i1 + 0.3], [-0.11, -0.14, -0.14, -0.11],
                transform=ax.get_xaxis_transform(), color=c_, lw=0.7, clip_on=False)
        ax.text((i0 + i1) / 2, -0.17, grp, transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=FS_XS, color=c_, clip_on=False)


PANELS = {"a": (panel_a, (W_ROW1["a"], ROW_H["abcd"])),
          "b": (panel_identity, (PAGE_W - W_ROW1["a"] - W_ROW1["cd"], ROW_H["abcd"])),
          "c": (panel_pct_consensus, (W_ROW1["cd"], ROW_H["abcd"] * 0.46)),
          "d": (panel_length_bp, (W_ROW1["cd"], ROW_H["abcd"] * 0.54)),
          "e": (panel_structure, (PAGE_W - W_ROW2["f"], ROW_H["ef"])),
          "f": (panel_family_tpm, (W_ROW2["f"], ROW_H["ef"])),
          "g": (panel_meth_profile, (W_ROW3["g"], ROW_H["ghi"])),
          "h": (panel_delta_groups, (W_ROW3["h"], ROW_H["ghi"])),
          "i": (panel_passenger_scatter, (PAGE_W - W_ROW3["g"] - W_ROW3["h"], ROW_H["ghi"]))}
# panels of the earlier layout, kept as functions and saved separately (not on the page):
#   panel_e_* (expression of the pilot / passenger copies) -> Supp Fig 6;  panel_f (log2FC per group),
#   panel_h (log2FC vs Δ5mC for all groups), panel_i (RNA + 5mC profile) -> drawn with --extra
EXTRA_PANELS = {"group_tpm": (panel_group_tpm, (W_ROW2["f"], ROW_H["ef"])),   # pilot/passenger version of f
                "delta_density": (panel_delta_density, (62, 54)),     # Δ5mC ridgeline (page panel h until Nov 2026)
                "passenger_clusters": (panel_passenger_clusters, (62, 54)),
                "expression": (panel_e, (65, 52)),
                "log2FC_groups": (panel_f, (50, 54)),
                "log2FC_vs_5mC_all": (panel_h, (60, 54)),
                "RNA_profile": (panel_i, (PAGE_W, 70))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)     # exact size (no tight bbox)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


E_VERSION_SIZE = {"family_all": (PAGE_W, 58)}      # e versions drawn at their own size (mm)


def draw_panel(p):
    fn, (w, h) = (EXTRA_PANELS if p in EXTRA_PANELS else PANELS)[p]
    fig = plt.figure(figsize=(w * MM, h * MM))
    fn(fig)
    save(fig, f"{FIG}{p}" if p in PANELS else f"{FIG}_extra_{p}")
    if p == "expression":                                                  # both versions of e, to choose E_STYLE
        for name, f_ in ((n_, f2) for n_, f2 in (("cpm", panel_e_cpm), ("split", panel_e_split),
                                                ("tpm", panel_e_tpm), ("family", panel_e_family),
                                                ("family_all", panel_e_family_all),
                                                ("stack", panel_e_stack), ("bars", panel_e_bars),
                                                ("venn", panel_e_venn)) if n_ in E_SAVE_VERSIONS):
            w_, h_ = E_VERSION_SIZE.get(name, (w, h))
            fig = plt.figure(figsize=(w_ * MM, h_ * MM))
            f_(fig)
            save(fig, f"{FIG}_extra_expression_{name}")


def draw_page():
    rest = PAGE_H - sum(ROW_H.values())
    fig = plt.figure(figsize=(PAGE_W * MM, PAGE_H * MM))
    subs_ = fig.subfigures(len(ROWS) + 1, 1, height_ratios=[ROW_H[k] for k, _ in ROWS] + [max(rest, 0.01)],
                           hspace=0.0)

    def draw_into(sfig, lab):
        PANELS[lab][0](sfig)
        sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    for sf_row, cols in zip(subs_[:len(ROWS)], [c for _, c in ROWS]):
        widths = [PANELS[c[0] if isinstance(c, tuple) else c][1][0] for c in cols]
        subs = sf_row.subfigures(1, len(cols), width_ratios=widths, wspace=0.0) if len(cols) > 1 else [sf_row]
        for sfig, col in zip(np.atleast_1d(subs), cols):
            if isinstance(col, tuple):                       # two panels stacked in one column
                hs = [PANELS[l][1][1] for l in col]
                for sub2, lab in zip(sfig.subfigures(len(col), 1, height_ratios=hs, hspace=0.0), col):
                    draw_into(sub2, lab)
            else:
                draw_into(sfig, col)
    save(fig, FIG)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", choices=list(PANELS) + list(EXTRA_PANELS),
                    help="draw only this panel (or one of the extras) from existing source data")
    ap.add_argument("--source-only", action="store_true", help="only rebuild the source data")
    ap.add_argument("--extra", action="store_true",
                    help="also draw the EXTRA_PANELS, which are earlier-layout "
                         "panels kept for reference and not part of the page")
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
    # The extras are not on the page and some depend on panel functions that
    # have since moved or been removed (panel_group_tpm calls SuppFig5.panel_d,
    # which no longer exists), so a default run must not fail on them.
    if a.extra:
        for p in EXTRA_PANELS:
            try:
                draw_panel(p)
            except Exception as exc:                                  # noqa: BLE001
                print(f"  extra panel {p!r} skipped: "
                      f"{type(exc).__name__}: {exc}")
    draw_page()


if __name__ == "__main__":
    sys.exit(main())