"""Shared figure utilities and the four-line chromatin profile."""

import os

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import style


PROFILE_MIN_N = 10
PROFILE_MARKS = ["H3K4me2", "H3K9me3", "H3K27me3"]
PROFILE_GROUPS = [
    ("new insertion", "new insertions"),
    ("passenger: expressed, no 5mC gain", "expressed, no gain"),
    ("passenger: expressed, 5mC gain", "expressed, 5mC gain"),
    ("passenger: not expressed", "not expressed"),
    ("other TEs", "other TEs (matched)"),
]
PROFILE_GROUP_COLORS = {
    "new insertion": style.sig(14),
    "passenger: not expressed": style.sig(3),
    "passenger: expressed, 5mC gain": style.sig(6),
    "passenger: expressed, no 5mC gain": style.sig(13),
    "other TEs": "#7a7a7a",
}
PROFILE_LINES = [
    ("IPO323_WT_parent", "WT parent"),
    ("IPO323_WT_18C_R3_SC2", "WT 18C R3 SC2"),
    ("IPO323_dim2_parent", "+dim2 parent"),
    ("IPO323_dim2_18C_R2_SC1", "+dim2 18C R2 SC1"),
]
PROFILE_LINE_COLORS = {line: (style.COL_MINUS if "_WT_" in line else style.COL_PLUS)
                       for line, _ in PROFILE_LINES}
PROFILE_LINE_STYLES = {line: ("-" if line.endswith("parent") else "--") for line, _ in PROFILE_LINES}


def clean_axes(ax):
    ax.spines[["top", "right"]].set_visible(False)


def plot_four_line_profiles(fig, source, normalization_file, show_all=True):
    fs_s, fs_xs = 6, 5
    if not os.path.exists(source):
        fig.text(0.5, 0.5, f"{os.path.basename(source)} not found", ha="center", va="center",
                 fontsize=fs_s, color="grey")
        return
    norm_labels = {"genome_mean": "(− genome mean)", "genome_z": "(genome z)", "none": ""}
    norm = ""
    if os.path.exists(normalization_file):
        norm = norm_labels.get(pd.read_csv(normalization_file, sep="\t").normalize.iloc[0], "")
    d = pd.read_csv(source, sep="\t")
    d["xp"] = np.where(d.region == "up", (d.x + 2000) / 2000, np.where(d.region == "body", 1 + d.x, 2 + d.x / 2000))
    w, h = 0.165, 0.22
    for r_, m in enumerate(PROFILE_MARKS):
        axes, lims = [], []
        for c_, (g, lab) in enumerate(PROFILE_GROUPS):
            ax = fig.add_axes([0.07 + c_ * 0.185, 0.70 - r_ * 0.25, w, h])
            for ln, _ in PROFILE_LINES:
                for rt, al, af, lw in ((("all", 0.3, 0.0, 0.6),) if show_all else ()) + (("unique", 1.0, 0.15, 0.9),):
                    x = d[(d.line == ln) & (d.group == g) & (d.mark == m) & (d.read_type == rt)].sort_values("xp")
                    if not len(x):
                        continue
                    y = x["mean"].where(x.n >= PROFILE_MIN_N)
                    e = x.se.where(x.n >= PROFILE_MIN_N)
                    if af:
                        ax.fill_between(x.xp, y - e, y + e, color=PROFILE_LINE_COLORS[ln], alpha=af, lw=0)
                    ax.plot(x.xp, y, color=PROFILE_LINE_COLORS[ln], ls=PROFILE_LINE_STYLES[ln], lw=lw, alpha=al)
                    lims += list((y - e.fillna(0)).dropna()) + list((y + e.fillna(0)).dropna())
            for v in (1, 2):
                ax.axvline(v, color="grey", lw=0.3, ls=":")
            ax.axhline(0, color="grey", lw=0.3)
            ax.set_xlim(0, 3)
            ax.set_xticks([0, 1, 2, 3], ["−2", "start", "end", "+2"] if r_ == len(PROFILE_MARKS) - 1 else [],
                          fontsize=fs_xs)
            ax.tick_params(labelsize=fs_xs)
            if r_ == 0:
                ax.set_title(lab, fontsize=fs_s, pad=3, color=PROFILE_GROUP_COLORS[g] if g != "other TEs" else "#555555")
            if c_ == 0:
                ax.set_ylabel(f"{m}\nlog2 ChIP/input {norm}", fontsize=fs_xs)
            else:
                ax.tick_params(labelleft=False)
            clean_axes(ax)
            axes.append(ax)
        if lims:
            limit = max(abs(v) for v in lims) * 1.06
            for ax in axes:
                ax.set_ylim(-limit, limit)
    handles = [Line2D([], [], color=PROFILE_LINE_COLORS[line], ls=PROFILE_LINE_STYLES[line], lw=1, label=lab)
               for line, lab in PROFILE_LINES] + \
        ([Line2D([], [], color="black", lw=0.8, alpha=0.3, label="all reads")] if show_all else [])
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=fs_xs, bbox_to_anchor=(0.5, 0.07),
               columnspacing=1.2, handlelength=2.2)
    fig.text(0.07, 0.985, f"x: kb from the copy (body scaled); mean ± SE over copies (unique reads); bins with < {PROFILE_MIN_N} copies not drawn; new "
             "insertions: WT SC2 only", fontsize=fs_xs, va="top", color="#555555")
