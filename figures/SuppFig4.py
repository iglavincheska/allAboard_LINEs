#!/usr/bin/env python3
"""Supplementary Figure 4 — sequence groups of the new IPO323 WT insertions

  a  insertions per sequence group (bars, largest first; singletons last), stacked by the TE-family annotation of
     the insertions, and the cumulative % of all insertions (line, right axis) — Pareto chart
  b  insertions of each group per replicate (dot area ~ count; an insertion found in > 1 replicate counts in each)
  c  longest ATG ORF per insertion (dots), bar = median per group
  d  RT (RVT_1) / EN (ERT) domain in the longest ORF: fraction of the group's insertions
  f  genome-wide parental loci with a blastn hit of the shared 3' tails (the fam_1058 3' end and the matching part of
     every group, merged into unique loci; >= 50 bp aligned, E <= 1e-5), by annotated TE family: the four LINE
     families, other TEs, and hits outside any TE annotation (all categories shown, also when 0)
  e  parental matches of the group consensus: rows = groups, columns = parental copies with a >= 99 % identical match
     covering >= 80 % of the consensus (E_MATCH_ID / E_MIN_QCOV); fill colour = identity, filled sector = fraction
     of the consensus covered (fixed circle size),
     red outline = the parental copy is annotated as a family none of the group's insertions has. Shaded column =
     copy matched by several groups. Column label = Earl Grey family of the parental copy.
  b-d share the group rows (same order as in a).

Steps:
  1. source data : FINAL/local/out/LINEs/* -> figures/source_data/SuppFig4/SuppFig4<panel>_*.tsv
  2. plots       : panels -> figures/output/SuppFig4<panel>.pdf/.png and the page (183 mm wide) -> SuppFig4.pdf/.png
Usage:
  python SuppFig4.py                 rebuild source data (if FINAL/local/out exists) and draw all panels + the page
  python SuppFig4.py --panel e       draw one panel from the existing source data
  python SuppFig4.py --source-only   only rebuild the source data
Upstream: LINE_01_insertions.py (+ LINE_02_group_table.py for the group table).
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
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
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Circle, Patch, Wedge
from matplotlib.legend_handler import HandlerBase
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style

FIG = "SuppFig4"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
LINES_OUT = os.path.join(LOCAL_OUT, "LINEs")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(FIGDIR, "source_data", FIG)
OUT = os.path.join(FIGDIR, "output")

FS_L, FS_M, FS_S, FS_XS, FS_PANEL = 7, 7, 6, 5, 8
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": FS_M, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.labelsize": FS_S, "ytick.labelsize": FS_S, "axes.labelsize": FS_M, "legend.fontsize": FS_S})
MM = 1 / 25.4

# ---- layout (mm): a | b c d | e | f
PAGE_W = 183
ROW_H = {"a": 45, "bcd": 78, "e": 85, "f": 22}
W_B, W_C = 62, 66                  # d gets the rest
W_E = PAGE_W                       # e full width; f = horizontal strip below it
BCD_BOTTOM, BCD_HEIGHT = 0.21, 0.65

# ---- parameters
REPS = ["R1", "R2", "R3"]
REP_COLOR = "#7f7f7f"
RT, EN = "RT (RVT_1)", "EN (ERT)"
DOM_COLORS = {"RT + EN": style.sig(11), "RT only": style.sig(10), "EN only": style.sig(8), "neither": "#e5e5e5"}
E_MATCH_ID, E_MATCH_BP = 99, 100   # e: parental matches shown (identity %, aligned bp; partial matches included)
E_MIN_QCOV = 0.8                   # e: matches covering < this fraction of the consensus are not shown
E_RADIUS = 3.5                     # e: circle radius in points
E_MISMATCH_COLOR = style.sig(4)    # e: outline when the parental copy's family differs from the group's insertions
E_MIN_ID = 99                      # e: colour scale lower limit (%)
E_CMAP = LinearSegmentedColormap.from_list("e_id", [style.sig(14), style.sig(13), "#17594a"])

FILES = {"groups": "SuppFig4ab_groups.tsv", "orf": "SuppFig4cd_ORF_per_insertion.tsv",
         "e": "SuppFig4e_parent_matches.tsv", "f": "SuppFig4f_3prime_tail_genome_loci.tsv"}


def src(k):
    return os.path.join(SRC, FILES[k])


def fam_short(f):
    return f if f in style.FAMILY_COLORS else "other"


def gkey(g):
    m = re.match(r"G(\d+)$", str(g))
    return (0, int(m.group(1))) if m else (1, str(g))


# =====================================================================================================
# 1. source data
# =====================================================================================================
def build_source():
    os.makedirs(SRC, exist_ok=True)
    gt = os.path.join(LINES_OUT, "LINE_group_table.tsv")
    if not os.path.exists(gt):
        print(f"  WARNING: {gt} not found (run LINE_02_group_table.py) -> a, b not rebuilt")
    else:
        t = pd.read_csv(gt, sep="\t")
        t["main_family"] = t.families.str.split(" ").str[0]
        t[["seq_group", "n_insertions", "families", "main_family"] + REPS].to_csv(src("groups"), sep="\t",
                                                                                 index=False)
    o = os.path.join(LINES_OUT, "05.LINEs.1_longest_ORF_per_insertion.tsv")
    if os.path.exists(o):
        d = pd.read_csv(o, sep="\t")
        d["seq_group"] = np.where(d.seq_group.astype(str).str.match(r"G\d+$"), d.seq_group, "singletons")
        d[["id", "family_label", "seq_group", "length", "longest_ORF_aa", "longest_open_frame_aa", RT, EN]].to_csv(
            src("orf"), sep="\t", index=False)
    # f: genome-wide blastn hits of the shared 3' tails (fam_1058 + every group; LINE_01 section 7b), merged into unique
    #    parental loci (hits of all queries overlapping on the same chromosome = one locus; family = most common)
    h = os.path.join(LINES_OUT, "05.LINEs.1_3prime_control_genome_hits.tsv")
    if os.path.exists(h):
        x = pd.read_csv(h, sep="\t", dtype={"sseqid": str})
        x["a"], x["b"] = x[["sstart", "send"]].min(axis=1), x[["sstart", "send"]].max(axis=1)
        x["fam"] = np.where(x.expected_family.astype(str).eq("True"), x.te_family,
                            np.where(x.te_family.eq("no TE annotation"), "no TE annotation", "other TE"))
        rows = []
        for c, d in x.sort_values(["sseqid", "a"]).groupby("sseqid"):
            cur, end = [], -1
            for r in d.itertuples():
                if cur and r.a > end:
                    rows.append((c, cur))
                    cur = []
                cur.append(r)
                end = max(end, r.b) if len(cur) > 1 else r.b
            if cur:
                rows.append((c, cur))
        loci = pd.DataFrame([{"chrom": c, "start": min(r.a for r in rs), "end": max(r.b for r in rs),
                              "family": pd.Series([r.fam for r in rs]).mode().iloc[0],
                              "n_queries": len({r.qseqid for r in rs}),
                              "max_identity": max(r.pident for r in rs)} for c, rs in rows])
        loci.to_csv(src("f"), sep="\t", index=False)
    lf = os.path.join(LINES_OUT, "05.LINEs.1_representative_parent_loci.tsv")
    if os.path.exists(lf):
        lo = pd.read_csv(lf, sep="\t")
        lo = lo[(lo.identity >= E_MATCH_ID) & (lo.aligned_bp >= E_MATCH_BP) & (lo.qcov >= E_MIN_QCOV)].copy()
        m = lo.parent_locus.str.extract(r"^(.+):(\d+)-(\d+)$")
        lo["chrom"], lo["a"], lo["b"] = m[0], m[1].astype(int), m[2].astype(int)
        lo = lo.sort_values(["chrom", "a"])
        key, last_c, last_b, k = [], None, -1, 0                       # overlapping loci = one parental copy (column)
        for c, a, b in zip(lo.chrom, lo.a, lo.b):
            if c != last_c or a > last_b:
                k += 1
                last_c, last_b = c, b
            else:
                last_b = max(last_b, b)
            key.append(k)
        lo["copy_key"] = key
        lo[["copy_key", "seq_group", "chrom", "a", "b", "parent_locus", "parent_copy", "parent_copy_family",
            "group_family", "identity", "qcov", "aligned_bp", "full_length", "frac_parent_copy_covered"]].to_csv(
            src("e"), sep="\t", index=False)
    print(f"Source data -> {SRC}")


# =====================================================================================================
# 2. panels
# =====================================================================================================
def _missing(fig, k):
    fig.text(0.5, 0.5, f"{FILES[k]} not found", ha="center", va="center", fontsize=FS_S, color="grey")


def _groups():
    return pd.read_csv(src("groups"), sep="\t").sort_values("seq_group", key=lambda s: s.map(gkey)).reset_index(drop=True)


def _row_axis(ax, n):
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks(range(n))
    for y in range(n):
        ax.axhline(y, color="#f0f0f0", lw=0.5, zorder=0)


def panel_a(fig):
    if not os.path.exists(src("groups")):
        return _missing(fig, "groups")
    t = _groups()
    ax = fig.add_axes([0.07, 0.2, 0.84, 0.7])
    x = np.arange(len(t))
    # stacked by the TE-family annotation of the member insertions ("fam_148 (10); fam_1222 (2)")
    comp = [dict((k, int(v)) for k, v in re.findall(r"(\S+) \((\d+)\)", str(f))) for f in t.families]
    fams_all = [f for f in style.FAMILY_COLORS if any(fam_short(k) == f for c in comp for k in c)]
    bottom = np.zeros(len(t))
    for f in fams_all:
        v = np.array([sum(n for k, n in c.items() if fam_short(k) == f) for c in comp], float)
        ax.bar(x, v, 0.75, bottom=bottom, color=style.FAMILY_COLORS[f], lw=0)
        bottom += v
    for xi, (n, c) in enumerate(zip(t.n_insertions, comp)):           # mixed groups: counts per family on top
        parts = [(f, sum(m for k, m in c.items() if fam_short(k) == f)) for f in fams_all]
        parts = [(f, m) for f, m in parts if m]
        if len(parts) > 1:
            y0 = n
            for f, m in parts[::-1]:
                ax.text(xi, y0, str(m), ha="center", va="bottom", fontsize=FS_XS, color=style.FAMILY_COLORS[f],
                        fontweight="bold")
                y0 += ax.get_ylim()[1] * 0.06
        else:
            ax.text(xi, n, str(n), ha="center", va="bottom", fontsize=FS_XS)
    ax.set_xticks(x, t.seq_group, rotation=0)
    ax.set_ylabel("insertions")
    ax.set_xlim(-0.6, len(t) - 0.4)
    ax.spines[["top"]].set_visible(False)
    ax2 = ax.twinx()
    cum = 100 * t.n_insertions.cumsum() / t.n_insertions.sum()
    ax2.plot(x, cum, color="black", lw=0.8, marker="o", ms=2)
    ax2.set_ylim(0, 105)
    ax2.set_ylabel("cumulative % of insertions")
    ax2.spines[["top"]].set_visible(False)
    for th in (50, 80):
        k = int(np.argmax(cum.to_numpy() >= th))
        ax2.annotate(f"≥ {th} % in {k + 1} group{'s' if k else ''}", (k, cum.iloc[k]), xytext=(8, -2),
                     textcoords="offset points", fontsize=FS_XS, va="top")
    ax.legend(handles=[Patch(color=style.FAMILY_COLORS[f], label=f) for f in fams_all], loc="center right",
              frameon=False, fontsize=FS_XS, handlelength=0.9, title="TE family of the insertion", title_fontsize=FS_XS)


def panel_f(fig):
    """horizontal 100 % bar: parental loci hit by the shared 3' tails, by annotated family."""
    if not os.path.exists(src("f")):
        return _missing(fig, "f")
    d = pd.read_csv(src("f"), sep="\t")
    order = ["fam_1058", "fam_148", "fam_164", "fam_1222", "other TE", "no TE annotation"]   # all listed, also if 0
    labels = {"other TE": "other TEs", "no TE annotation": "non-TE"}
    cols = {**style.FAMILY_COLORS, "other TE": "#7f7f7f", "no TE annotation": "#d9d9d9"}
    n_all = len(d)
    ax = fig.add_axes([0.1, 0.42, 0.62, 0.3])
    left = 0.0
    for f in order:
        n = int((d.family == f).sum())
        w = 100 * n / n_all if n_all else 0
        ax.barh(0, w, 0.8, left=left, color=cols[f], lw=0.4, edgecolor="white")
        if w >= 6:
            ax.text(left + w / 2, 0, f"{labels.get(f, f)}\n{n}", ha="center", va="center", fontsize=FS_XS,
                    color="white" if f in ("fam_1058", "fam_148", "fam_1222") else "black")
        left += w
    small = [f"{labels.get(f, f)}: {int((d.family == f).sum())}" for f in order
             if 100 * (d.family == f).sum() / max(n_all, 1) < 6]
    ax.text(100.8, 0, "; ".join(small), ha="left", va="center", fontsize=FS_XS)
    ax.set_xlim(0, 100)
    ax.set_yticks([0], [f"{n_all} loci"])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("% of parental loci with a 3' tail hit", fontsize=FS_S, labelpad=1)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_title(f"shared 3' tail (fam_1058 3' end + the matching part of all {d.n_queries.max()} groups): genome-wide "
                 "hits in the parent, by annotated TE", fontsize=FS_S, loc="left", pad=3)
def panel_b(fig):
    if not os.path.exists(src("groups")):
        return _missing(fig, "groups")
    t = _groups()
    ax = fig.add_axes([0.3, BCD_BOTTOM, 0.62, BCD_HEIGHT])
    mx = max(1, t[REPS].to_numpy().max())
    for y, r in t.iterrows():
        col = style.FAMILY_COLORS.get(fam_short(r.main_family), "#bdbdbd")
        for x, rr in enumerate(REPS):
            v = r[rr]
            if v:
                ax.scatter(x, y, s=4 + 120 * v / mx, color=col, edgecolor="black", lw=0.3, zorder=3)
                ax.text(x + 0.25, y, str(int(v)), va="center", fontsize=FS_XS)
    _row_axis(ax, len(t))
    ax.set_yticklabels([f"{g} (n = {n})" for g, n in zip(t.seq_group, t.n_insertions)], fontsize=FS_XS)
    ax.set_xticks(range(len(REPS)), REPS)
    ax.xaxis.tick_top()
    ax.set_xlim(-0.5, len(REPS) - 0.3)
    ax.spines[["bottom", "right"]].set_visible(False)
    ax.set_title("insertions per replicate", fontsize=FS_S, pad=10)


def panel_c(fig):
    if not (os.path.exists(src("orf")) and os.path.exists(src("groups"))):
        return _missing(fig, "orf")
    t = _groups()
    d = pd.read_csv(src("orf"), sep="\t")
    ax = fig.add_axes([0.06, BCD_BOTTOM, 0.7, BCD_HEIGHT])
    rng = np.random.default_rng(3)
    for y, g in enumerate(t.seq_group):
        x = d[d.seq_group == g]
        v = x.longest_ORF_aa.to_numpy(float)
        cols = [style.FAMILY_COLORS.get(fam_short(f), "#bdbdbd") for f in x.family_label]
        ax.scatter(v, y + rng.uniform(-0.2, 0.2, len(v)), s=5, c=cols, lw=0, alpha=0.8, zorder=3)
        if len(v):
            ax.plot([np.median(v)] * 2, [y - 0.32, y + 0.32], color="black", lw=1.1, zorder=4)
            ax.text(1.02, y, f"{int(np.median(v))} aa", transform=ax.get_yaxis_transform(), va="center",
                    fontsize=FS_XS)
    _row_axis(ax, len(t))
    ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xscale("log")
    ax.set_xlim(20, 1729.6)
    ax.set_xlabel("longest ORF (aa)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("longest ORF per insertion (bar = median)", fontsize=FS_S, pad=10)


def panel_d(fig):
    if not (os.path.exists(src("orf")) and os.path.exists(src("groups"))):
        return _missing(fig, "orf")
    t = _groups()
    d = pd.read_csv(src("orf"), sep="\t")
    for c in (RT, EN):
        d[c] = d[c].astype(str).eq("True")
    ax = fig.add_axes([0.06, BCD_BOTTOM, 0.6, BCD_HEIGHT])
    for y, g in enumerate(t.seq_group):
        x = d[d.seq_group == g]
        n = max(len(x), 1)
        cnt = {"RT + EN": int((x[RT] & x[EN]).sum()), "RT only": int((x[RT] & ~x[EN]).sum()),
               "EN only": int((~x[RT] & x[EN]).sum())}
        cnt["neither"] = len(x) - sum(cnt.values())
        left = 0
        for k, col in DOM_COLORS.items():
            ax.barh(y, cnt[k] / n, left=left, height=0.6, color=col, lw=0)
            left += cnt[k] / n
        ax.text(1.03, y, f"{int(x[RT].sum())} RT, {int(x[EN].sum())} EN / {len(x)}", transform=ax.get_yaxis_transform(),
                va="center", fontsize=FS_XS)
    _row_axis(ax, len(t))
    ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of insertions")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("RT / EN in the longest ORF", fontsize=FS_S, pad=10)
    fig.legend(handles=[Patch(color=c, label=k) for k, c in DOM_COLORS.items()], loc="lower center",
               bbox_to_anchor=(0.4, 0.0), ncol=4, frameon=False, fontsize=FS_XS, handlelength=0.9, columnspacing=0.7)


def coverage_artists(center, radius, q, color, edgecolor, lw, transform=None):
    kwargs = {} if transform is None else {"transform": transform}
    return [
        Circle(center, radius, facecolor="white", edgecolor="none", **kwargs),
        Wedge(center, radius, 90, 90 + 360 * q, facecolor=color, edgecolor="none", **kwargs),
        Circle(center, radius, facecolor="none", edgecolor=edgecolor, lw=lw, **kwargs),
    ]


class CoverageLegendHandler(HandlerBase):
    def create_artists(self, legend, handle, xdescent, ydescent, width, height, fontsize, trans):
        q, color, edgecolor, lw = handle
        center = (xdescent + width / 2, ydescent + height / 2)
        return coverage_artists(center, fontsize * 0.65, q, color, edgecolor, lw, trans)


def panel_e(fig):
    if not (os.path.exists(src("e")) and os.path.exists(src("groups"))):
        return _missing(fig, "e")
    t = _groups()
    t = t[t.seq_group != "singletons"].reset_index(drop=True)
    lo = pd.read_csv(src("e"), sep="\t")
    rows = {g: i for i, g in enumerate(t.seq_group)}
    gfams = {g: set(re.findall(r"(fam_\d+)", str(f))) for g, f in zip(t.seq_group, t.families)}
    # columns: parental copies, ordered by the first group that matches them, then position
    first = lo.groupby("copy_key").seq_group.agg(lambda x: min(rows.get(g, 999) for g in x))
    cols = first.sort_values(kind="stable").index.tolist()
    cpos = {c: j for j, c in enumerate(cols)}
    ax = fig.add_axes([0.18, 0.36, 0.62, 0.6])
    norm = Normalize(E_MIN_ID, 100)
    for r in lo.itertuples():
        if r.seq_group not in rows:
            continue
        x, y = cpos[r.copy_key], rows[r.seq_group]
        mism = str(r.parent_copy_family) not in gfams.get(r.seq_group, set())
        box = DrawingArea(2 * E_RADIUS, 2 * E_RADIUS, 0, 0)
        for artist in coverage_artists((E_RADIUS, E_RADIUS), E_RADIUS, r.qcov, E_CMAP(norm(r.identity)),
                                       E_MISMATCH_COLOR if mism else "black", 1.1 if mism else 0.3):
            box.add_artist(artist)
        ax.add_artist(AnnotationBbox(box, (x, y), frameon=False, pad=0, zorder=3))
    for c in cols:                                                    # copies matched by > 1 group
        if lo[lo.copy_key == c].seq_group.nunique() > 1:
            ax.axvspan(cpos[c] - 0.45, cpos[c] + 0.45, color="#f2e6f0", zorder=0)
    _row_axis(ax, len(t))
    ax.set_yticklabels([f"{g} [{', '.join(sorted(gfams[g]))}]" for g in t.seq_group], fontsize=FS_XS)
    lab_rows = lo.drop_duplicates("copy_key").set_index("copy_key").loc[cols]
    fam = lab_rows.parent_copy_family.astype(str)
    short = lab_rows.chrom.str.replace("_RagTag", "", regex=False) + ":" + lab_rows.a.astype(str)
    ax.set_xticks(range(len(cols)), [f"{f} chr{l}" for f, l in zip(fam, short)], rotation=90, fontsize=FS_XS)
    for lab, f in zip(ax.get_xticklabels(), fam):
        lab.set_color(style.FAMILY_COLORS.get(f, "#7f7f7f"))
    ax.set_xlim(-0.6, len(cols) - 0.4)
    for j in range(len(cols)):
        ax.axvline(j, color="#f0f0f0", lw=0.5, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("parental copy (Earl Grey family, chromosome:start)", labelpad=2)
    cax = fig.add_axes([0.83, 0.7, 0.015, 0.25])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=E_CMAP), cax=cax)
    cb.set_label("identity (%)", fontsize=FS_XS)
    cb.ax.tick_params(labelsize=FS_XS)
    hs = [(q, "#9a9a9a", "black", 0.3) for q in (E_MIN_QCOV, (E_MIN_QCOV + 1) / 2, 1.0)]
    hs.append((1.0, "white", E_MISMATCH_COLOR, 1.1))
    labels = ["80 %", "90 %", "100 %", "parental copy:\nother family"]
    fig.legend(handles=hs, labels=labels, handler_map={tuple: CoverageLegendHandler()},
               loc="upper left", bbox_to_anchor=(0.815, 0.64), frameon=False, fontsize=FS_XS,
               title="consensus covered", title_fontsize=FS_XS, labelspacing=0.9, handletextpad=0.6)


PANELS = {"a": (panel_a, (PAGE_W, ROW_H["a"])), "f": (panel_f, (PAGE_W, ROW_H["f"])), "b": (panel_b, (W_B, ROW_H["bcd"])),
          "c": (panel_c, (W_C, ROW_H["bcd"])), "d": (panel_d, (PAGE_W - W_B - W_C, ROW_H["bcd"])),
          "e": (panel_e, (W_E, ROW_H["e"]))}


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf/.png")


def draw_panel(p):
    fn, (w, h) = PANELS[p]
    fig = plt.figure(figsize=(w * MM, h * MM))
    fn(fig)
    save(fig, f"{FIG}{p}")


def draw_page():
    H = sum(ROW_H.values())
    fig = plt.figure(figsize=(PAGE_W * MM, H * MM))
    r1, r2, r3, r4 = fig.subfigures(4, 1, height_ratios=list(ROW_H.values()), hspace=0.0)
    for sf_row, labs in ((r1, "a"), (r2, "bcd"), (r3, "e"), (r4, "f")):
        widths = [PANELS[l][1][0] for l in labs]
        subs = sf_row.subfigures(1, len(labs), width_ratios=widths, wspace=0.0) if len(labs) > 1 else [sf_row]
        for sfig, lab in zip(np.atleast_1d(subs), labs):
            PANELS[lab][0](sfig)
            sfig.text(0.004, 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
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
    if a.source_only:
        return
    for p in PANELS:
        draw_panel(p)
    draw_page()


if __name__ == "__main__":
    sys.exit(main())