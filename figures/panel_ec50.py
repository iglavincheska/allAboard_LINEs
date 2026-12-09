#!/usr/bin/env python3
"""Panel g of Figure 5: terbinafine EC50, no-insert vs type II insert.

Lifted unchanged (apart from being sized and saved on its own) from panel B of
the MFS1 main figure, so the composed figure and the standalone figure show the
same panel. Writes SVG when --out ends in .svg, which is what the assembler
wants; any other extension matplotlib understands also works.

Usage
-----
python3 /home/claude/scripts/panel_ec50.py \
    --phenotypes /Users/iglavinchesk/packages/dfam/phenotypes_mfs1.txt \
    --figsize 3.5x2.4 \
    --out /path/to/panel_g_ec50.svg
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# --------------------------------------------------------------------------- #
# Nature style: text 5-7 pt, one sans-serif face, text kept editable.
NATURE_MAX_PT = 7.0
NATURE_MIN_PT = 5.0


def nature_fonttype(text="editable", family="Arial"):
    """How text is stored.

    editable: the SVG names the font and stores text as text, which Nature
      requires for the final file. The renderer must have that exact family;
      if it substitutes one with different glyph widths, labels that were
      placed just clear of each other can collide, because matplotlib baked
      in the positions but not the widths.
    outline: glyphs become paths. Appearance is then identical everywhere and
      nothing can collide, but Nature does not accept outlined text, so use
      it for drafts and for showing people, not for submission.
    PDF is unaffected either way: fonttype 42 embeds a subset of the face.
    """
    import matplotlib
    matplotlib.rcParams["svg.fonttype"] = "none" if text == "editable" else "path"
    matplotlib.rcParams["pdf.fonttype"] = 42       # TrueType, not Type 3
    matplotlib.rcParams["ps.fonttype"] = 42

    # Defaults matter as well as the post-pass: saving with
    # bbox_inches="tight" draws the figure again, and any tick label the
    # locator regenerates then takes its size from here, not from the pass.
    import matplotlib.font_manager as fm
    have = {f.name for f in fm.fontManager.ttflist}
    fam = [f for f in (family, "Helvetica", "Arial", "Nimbus Sans",
                       "Liberation Sans", "DejaVu Sans") if f in have]
    if fam:
        matplotlib.rcParams["font.family"] = "sans-serif"
        matplotlib.rcParams["font.sans-serif"] = fam
    for k, v in (("font.size", NATURE_MAX_PT),
                 ("axes.labelsize", NATURE_MAX_PT),
                 ("axes.titlesize", NATURE_MAX_PT),
                 ("xtick.labelsize", NATURE_MAX_PT - 1),
                 ("ytick.labelsize", NATURE_MAX_PT - 1),
                 ("legend.fontsize", NATURE_MAX_PT - 1),
                 ("legend.title_fontsize", NATURE_MAX_PT),
                 ("figure.titlesize", NATURE_MAX_PT)):
        matplotlib.rcParams[k] = v


def nature_style(fig, max_pt=NATURE_MAX_PT, min_pt=NATURE_MIN_PT,
                 family="Arial", line_pt=0.4, tick_len=2.0, verbose=True):
    """Scale every text object so the largest lands on max_pt, clamp at min_pt,
    set one sans-serif family throughout, and thin spines and ticks."""
    import matplotlib.text as mtext
    import matplotlib.font_manager as fm

    have = {f.name for f in fm.fontManager.ttflist}
    fam = next((f for f in (family, "Helvetica", "Arial", "Nimbus Sans",
                            "Liberation Sans", "DejaVu Sans") if f in have), None)
    if fam is None and verbose:
        print("  note: no sans-serif face found; leaving the font family alone")

    texts = [t for t in fig.findobj(mtext.Text) if t.get_text().strip()]
    if texts:
        biggest = max(t.get_fontsize() for t in texts)
        scale = min(1.0, max_pt / biggest) if biggest else 1.0
        for t in texts:
            t.set_fontsize(min(max_pt, max(min_pt, t.get_fontsize() * scale)))
            if fam:
                t.set_fontfamily(fam)
        if verbose:
            final = [t.get_fontsize() for t in texts]
            print(f"  nature style: {len(texts)} text objects, "
                  f"{min(final):.1f}-{max(final):.1f} pt "
                  f"(was up to {biggest:.1f} pt, scaled by {scale:.2f})"
                  + (f", {fam}" if fam else ""))

    for ax in fig.get_axes():
        for sp in ax.spines.values():
            sp.set_linewidth(line_pt)
        ax.tick_params(which="both", width=line_pt, length=tick_len)
        for ln in ax.get_lines():
            if ln.get_linewidth() > 1.0:
                ln.set_linewidth(min(ln.get_linewidth(), 1.0))
    for lg in [a.get_legend() for a in fig.get_axes()] + list(fig.legends):
        if lg is not None:
            lg.get_frame().set_linewidth(line_pt)

SIGNAC = ["#fbe183", "#f4c40f", "#fe9b00", "#d8443c", "#9b3441", "#de597c",
          "#e87b89", "#e6a2a6", "#aa7aa1", "#9f5691", "#633372", "#1f6e9c",
          "#2b9b81", "#92c051"]
GREY, DARK = "#9a9a9a", "#444444"
# PMFS1 genotypes run on a warm Signac ramp, deliberately avoiding the greens
# and purples that denote TE families elsewhere in the figure (fam_1058
# #9f5691, fam_148 #2b9b81, fam_164 #92c051) and the primer red #d8443c.
C = {"no-insert": GREY,
     "IIA": "#fbe183", "IIB": "#f4c40f", "IIC": "#fe9b00",
     "IID": "#e87b89", "IIE": "#de597c", "IIF": "#9b3441"}
REF_COL = "#1f6e9c"      # the IPO323 + type IIA reference line
REFS = {"Ref_IIA", "Ref_I", "Ref_III", "IPO323"}
SUB_ORDER = ["IIA", "IIB", "IIC", "IID", "IIE", "IIF"]


def write_source_data(path, d, noins, t2, sub_order, band, ref_iia, ymax,
                      value):
    """The numbers behind the panel, as drawn.

    Two files: the per-isolate values, and the summary statistics printed
    under the panel.  Every field isolate is listed, with `group` saying
    which box it entered -- the panel draws only the no-insert isolates and
    the type II subtypes, so isolates of other genotypes are present but
    marked `not plotted` rather than silently dropped.
    """
    t2_ids = set(t2.strain)
    ni_ids = set(noins.strain)

    def grp(st):
        if st in ni_ids:
            return "no-insert"
        return "type II insert" if st in t2_ids else "not plotted"

    pts = d[["strain", "genotype", value]].copy()
    pts.insert(2, "group", [grp(x) for x in pts.strain])
    pts["above_y_axis_cap"] = (pts[value] > ymax) if ymax else False
    pts = pts.sort_values(["group", "genotype", value])
    pts.to_csv(path, sep="\t", index=False, float_format="%.6g")

    rows = []
    for lab, v in (("no-insert", noins[value]), ("type II insert", t2[value])):
        rows.append({"statistic": "group", "group": lab, "n": len(v),
                     "median": v.median(), "q1": v.quantile(.25),
                     "q3": v.quantile(.75), "value": ""})
    rows.append({"statistic": "no-insert IQR band (shaded)", "group": "",
                 "n": "", "median": "", "q1": band[0], "q3": band[1],
                 "value": ""})
    if ref_iia is not None:
        rows.append({"statistic": "Ref_IIA reference line", "group": "",
                     "n": "", "median": "", "q1": "", "q3": "",
                     "value": ref_iia})
    m2, m0 = t2[value].median(), noins[value].median()
    if m2 and m0:
        rows.append({"statistic": "ratio of medians", "group": "", "n": "",
                     "median": "", "q1": "", "q3": "", "value": m2 / m0})
        try:
            from scipy.stats import mannwhitneyu
            u, pv = mannwhitneyu(t2[value].values, noins[value].values,
                                 alternative="two-sided")
            rows.append({"statistic": "Mann-Whitney U", "group": "", "n": "",
                         "median": "", "q1": "", "q3": "", "value": u})
            rows.append({"statistic": "Mann-Whitney p (two-sided)", "group": "",
                         "n": "", "median": "", "q1": "", "q3": "",
                         "value": pv})
        except ImportError:
            pass
    rows.append({"statistic": "subtypes pooled as type II", "group":
                 ", ".join(sub_order), "n": "", "median": "", "q1": "",
                 "q3": "", "value": ""})
    # float_format does not reach columns that hold both numbers and text,
    # so the numbers are formatted here instead of printing full repr.
    def fmt(v):
        return f"{v:.6g}" if isinstance(v, (int, float)) and v != "" else v

    st = os.path.splitext(path)[0] + "_stats.tsv"
    pd.DataFrame([{k: fmt(v) for k, v in r.items()} for r in rows]) \
        .to_csv(st, sep="\t", index=False)
    print(f"  source data -> {path}")
    print(f"               {st}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--phenotypes", required=True,
                   help="phenotypes_mfs1.txt")
    p.add_argument("--out", required=True)
    p.add_argument("--value", choices=["ec50", "rf"], default="ec50")
    p.add_argument("--figsize", default="3.5x2.4",
                   help="WxH in inches")
    p.add_argument("--effect", default=None,
                   help="text for the arrow annotation, e.g. "
                        "'2.4x median, p = 7e-9'. Omitted when absent, so the "
                        "panel never carries a statistic this script did not "
                        "compute.")
    p.add_argument("--ymax", type=float, default=None,
                   help="upper y limit. Points above it are still plotted but "
                        "fall outside the axes, so the script counts them and "
                        "warns rather than hiding them silently.")
    p.add_argument("--effect-y", type=float, default=None,
                   help="y position of the --effect arrow. Default: in the "
                        "headroom above the reference line when the axis has "
                        "any, otherwise just below it.")
    p.add_argument("--source-data", default=None,
                   help="write the plotted values to this TSV, plus the "
                        "summary statistics to <stem>_stats.tsv")
    p.add_argument("--no-legend", action="store_true")
    p.add_argument("--legend-pos", choices=["in", "below", "right", "none"],
                   default="in",
                   help="below/right move the genotype key outside the axes, "
                        "which a narrow panel in a composed figure needs")
    p.add_argument("--text", choices=["editable", "outline"],
                   default="editable",
                   help="outline: convert glyphs to paths so the panel looks "
                        "the same everywhere and labels cannot collide. Use "
                        "it for drafts; Nature requires editable text in the "
                        "submitted file.")
    p.add_argument("--font", default="Arial",
                   help="font family written into the SVG. The first of this, "
                        "Helvetica, Arial, Nimbus Sans, Liberation Sans or "
                        "DejaVu Sans that the system has is used, and the "
                        "chosen one is reported. Use the same value for every "
                        "panel or the figure mixes typefaces.")
    p.add_argument("--style", choices=["none", "nature"], default="none",
                   help="nature: cap all text at 7 pt, use Arial/Helvetica "
                        "throughout, thin the rules, and keep text editable "
                        "in SVG/PDF as Nature requires")
    a = p.parse_args()

    if a.style == "nature":
        nature_fonttype(a.text, a.font)

    try:
        w, h = (float(v) for v in a.figsize.lower().replace(",", "x").split("x"))
    except ValueError:
        sys.exit("--figsize wants WxH in inches, e.g. 3.5x2.4")

    ylab = {"rf": "resistance factor (EC50 / IPO323)",
            "ec50": "terbinafine EC50 (µg/mL)"}[a.value]

    d = pd.read_csv(a.phenotypes, sep="\t", na_values=["NA"])
    d.columns = [c.strip() for c in d.columns]
    d = d.rename(columns={"Strain name": "strain",
                          "Consensus PMFS1 genotype": "genotype",
                          "Resistance Factor": "rf", "EC50 mean": "ec50"})
    missing = {"strain", "genotype", a.value} - set(d.columns)
    if missing:
        sys.exit(f"{a.phenotypes} lacks column(s): {', '.join(sorted(missing))}")
    d = d.dropna(subset=[a.value])

    ref_rows = d.loc[d.strain == "Ref_IIA", a.value]
    ref_iia = float(ref_rows.iloc[0]) if len(ref_rows) else None
    d = d[~d.strain.isin(REFS)]                      # field isolates only

    noins = d[d.genotype == "no-insert"]
    if noins.empty:
        sys.exit("no rows with genotype 'no-insert'")
    band = (noins[a.value].quantile(.25), noins[a.value].quantile(.75))
    ymax = a.ymax if a.ymax is not None else \
        max(d[a.value].max(), ref_iia or 0) * 1.18
    if a.ymax is not None:
        n_over = int((d[a.value] > a.ymax).sum())
        if n_over:
            top = d.loc[d[a.value] > a.ymax, ["strain", "genotype", a.value]]
            print(f"  WARNING: {n_over} point(s) lie above --ymax {a.ymax:g} "
                  f"and are cut off:")
            for _, r in top.sort_values(a.value, ascending=False).iterrows():
                print(f"    {r['strain']:<12} {r['genotype']:<10} "
                      f"{r[a.value]:.4g}")
        if ref_iia is not None and ref_iia > a.ymax:
            print(f"  WARNING: the Ref_IIA line ({ref_iia:.4g}) is above "
                  f"--ymax {a.ymax:g} and will not be drawn")
    y_n = -.10 * ymax

    sub_order = [g for g in SUB_ORDER if (d.genotype == g).any()]
    t2 = d[d.genotype.isin(sub_order)]

    fig, ax = plt.subplots(figsize=(w, h))
    ax.axhspan(*band, color=GREY, alpha=.14, zorder=0)
    ax.axhline(noins[a.value].median(), color=GREY, ls="--", lw=1, zorder=0)
    if a.value == "rf":
        ax.axhline(1.0, color=DARK, ls=":", lw=.9, zorder=0)

    for i, v in enumerate((noins[a.value].values, t2[a.value].values)):
        bp = ax.boxplot(v, positions=[i], widths=.52, patch_artist=True,
                        showfliers=False, medianprops=dict(color="#333", lw=1.5))
        bp["boxes"][0].set(facecolor=GREY if i == 0 else "#cfcfcf",
                           alpha=.28, edgecolor="#777")
        for whisker in bp["whiskers"] + bp["caps"]:
            whisker.set(color="#777")
        ax.text(i, y_n, f"n={len(v)}", ha="center", fontsize=7.5, color="#666")

    rng = np.random.default_rng(0)
    ax.scatter(rng.normal(0, .075, len(noins)), noins[a.value].values, s=18,
               color=GREY, edgecolor="white", linewidth=.35, zorder=3)
    for g in sub_order:
        v = t2.loc[t2.genotype == g, a.value].values
        ax.scatter(rng.normal(1, .085, len(v)), v, s=20, color=C[g], label=g,
                   edgecolor="white", linewidth=.35, zorder=3)

    if ref_iia is not None:
        ax.axhline(ref_iia, color=REF_COL, lw=1.3, zorder=2)
        ax.text(-0.55, ref_iia * 0.985, "IPO323 + type IIA (reference)",
                fontsize=7, color=REF_COL, ha="left", va="top")

    pos = "none" if a.no_legend else a.legend_pos
    common = dict(title="insert type", title_fontsize=7.5, fontsize=7,
                  frameon=False, columnspacing=.9, handletextpad=.25,
                  borderpad=.2, labelspacing=.3)
    if pos == "below":
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3,
                  **common)
    elif pos == "right":
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), ncol=1, **common)
    elif pos == "in":
        # anchored to the very top: with an explicit --ymax the headroom is
        # above the reference line, and anchoring lower drops the legend
        # straight onto that line's label
        ax.legend(loc="upper left", bbox_to_anchor=(-.02, 1.0), ncol=2,
                  **common)

    ax.set_xticks([0, 1])
    ax.set_xticklabels(["no insert", "type II insert"], fontsize=8.5)
    ax.set_ylabel(ylab, fontsize=8.5)
    ax.set_ylim(-.14 * ymax, ymax)
    ax.set_xlim(-.6, 2.1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=7.5)

    if a.effect:
        # above the reference line when the axis leaves room, else below it
        if a.effect_y is not None:
            y_eff = a.effect_y
        elif ref_iia is None or ymax > ref_iia * 1.30:
            y_eff = 0.90 * ymax
        else:
            y_eff = ref_iia * 0.76
        ax.annotate("", xy=(1, y_eff), xytext=(0, y_eff),
                    arrowprops=dict(arrowstyle="<->", color=DARK, lw=.9))
        ax.text(.5, y_eff * 1.03, a.effect, ha="center", va="bottom",
                fontsize=7.5, color=DARK)

    if a.style == "nature":
        nature_style(fig, family=a.font)
    fig.savefig(a.out, bbox_inches="tight",
                **({} if a.out.lower().endswith((".svg", ".pdf")) else {"dpi": 300}))
    print(f"wrote {a.out}")
    print(f"  no insert: n = {len(noins)}, median {noins[a.value].median():.4g}")
    print(f"  type II:   n = {len(t2)}, median {t2[a.value].median():.4g}"
          f"  ({', '.join(sub_order)})")
    if t2[a.value].median() and noins[a.value].median():
        ratio = t2[a.value].median() / noins[a.value].median()
        print(f"  ratio of medians: {ratio:.2f}x")
        try:
            from scipy.stats import mannwhitneyu
            u, pv = mannwhitneyu(t2[a.value].values, noins[a.value].values,
                                 alternative="two-sided")
            print(f"  Mann-Whitney U = {u:.0f}, two-sided p = {pv:.3g}")
            print(f"  pass --effect '{ratio:.1f}x median, p = {pv:.2g}' to "
                  f"annotate the panel with these numbers")
        except ImportError:
            print("  (install scipy for the Mann-Whitney p-value)")

    if a.source_data:
        write_source_data(a.source_data, d, noins, t2, sub_order, band,
                          ref_iia, a.ymax, a.value)


if __name__ == "__main__":
    main()