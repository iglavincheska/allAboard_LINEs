#!/usr/bin/env python3
"""
Show that the MFS1 promoter insert is attributable to the pilot/passenger LINEs.

Two views of the same BLAST table (12- or 13-column outfmt 6):

  --mode scatter   one point per HSP: alignment length vs % identity,
                   coloured by pilot / passenger / other.
                   Makes the attribution and the separation from background
                   visible without any claim about where in the element the
                   match falls.

  --mode tiles     one tile per query (strain), coloured by the family of its
                   best hit, wrapped into rows. Makes "every strain, same
                   family" immediate; works as a strip under another panel.

  --mode both      scatter on top, tile strip underneath, one figure.

Usage
-----
python3 /home/claude/scripts/plot_blast_attribution.py \
    --blast  /path/to/mfs1_w2020_vs_ZymTri_2023.manCurTE.v1_0.tsv \
    --mode   both \
    --out    /path/to/insert_attribution.pdf
"""

import argparse
import re
import sys
from math import ceil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
import matplotlib.patheffects as pe
import math

# MetBrewer "Signac"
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

# Family colours match fam_pal in WWpop_common.R, so a family keeps one colour
# across every panel of the figure: pilot = family_1058, passenger = family_148.
COL = {"pilot": "#9f5691", "passenger": "#2b9b81", "other": "#bfbfbf"}

# Structural context in the map is deliberately desaturated, so the family
# colours above carry the signal and nothing competes with them.
MFS1_BLOCK = "#d7e4ec"      # stretches that align to the MFS1 locus
INSERT_BG  = "#f2f2f2"      # the rest of the amplicon, i.e. the insert
GENE_COL   = "#633372"      # the MFS1 gene body and its start
PRIMER_COL = "#d8443c"      # primers, distinct from every family colour
MAIN_H = .46                # height of a TE bar in the map; the pilot
                            # underline is half of it
ZORD = {"other": 2, "passenger": 3, "pilot": 4}


# Plotted values, collected at the point each point or bar is drawn so the
# exported table cannot drift from the figure.  Written by --source-data.
SOURCE_ROWS = []


def shade(hex_colour, frac):
    """Blend a hex colour toward white by frac (0 = unchanged, 1 = white)."""
    h = hex_colour.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    r, g, b = (int(c + (255 - c) * frac) for c in (r, g, b))
    return f"#{r:02x}{g:02x}{b:02x}"

# sequential ramp built from Signac, light -> dark so it reads monotonically
EVAL_CMAP = LinearSegmentedColormap.from_list(
    "signac_seq", ["#fbe183", "#fe9b00", "#9f5691", "#633372"])
EVAL_FLOOR = 1e-180        # E-values reported as 0 are clamped here


def neglog10_evalue(e):
    return -math.log10(max(e, EVAL_FLOOR)) if e > 0 else -math.log10(EVAL_FLOOR)

COLS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore"]

# subject IDs seen so far:
#   ZymTri_2023_family_148#LINE                              -> 148
#   ZYMTRI_2023_FAMILY_148_3_RagTag_3403462_3404286|fam148   -> 148
#   family-1222_consensus                                    -> 1222
FAM_RE_SUFFIX = re.compile(r"\|\s*fam[_-]?(\d+)", re.IGNORECASE)
FAM_RE_LONG = re.compile(r"family[_-](\d+)", re.IGNORECASE)


def family_of(sseqid):
    """Family number from a subject ID, or None. Case-insensitive; the
    explicit |famNNN suffix wins over the long form when both are present."""
    m = FAM_RE_SUFFIX.search(sseqid) or FAM_RE_LONG.search(sseqid)
    return m.group(1) if m else None


def query_signature(rows_of_query):
    """Fingerprint of one query's whole HSP set. Two identical sequences give
    byte-identical BLAST output, so an identical signature means an identical
    (or indistinguishable) query."""
    return tuple(sorted(
        (r["sseqid"], round(r["pident"], 3), r["length"], r["qstart"], r["qend"])
        for r in rows_of_query))


def profile_signature(rows_of_query):
    """Coarser fingerprint: best identity/length/bitscore per subject family,
    ignoring query coordinates. Two amplicons carrying the same insert but
    trimmed differently collapse together; 'identical' would keep them apart."""
    best = {}
    for r in rows_of_query:
        fam = family_of(r["sseqid"]) or r["sseqid"]
        v = (round(r["pident"], 1), r["length"], round(r["bitscore"], 1))
        if fam not in best or v > best[fam]:
            best[fam] = v
    return tuple(sorted(best.items()))


def collapse_queries(rows, how, groups_file):
    """Return (rows, member_count_by_query) with one representative query per
    haplotype. Prevents 42 clonally identical amplicons from being plotted as
    42 independent observations."""
    by_q = {}
    for r in rows:
        by_q.setdefault(r["qseqid"], []).append(r)

    if groups_file:
        grp = {}
        with open(groups_file) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0] and not f[0].startswith("#"):
                    grp[f[0]] = f[1]
        missing = [q for q in by_q if q not in grp]
        if missing:
            sys.exit(f"--groups is missing {len(missing)} queries, "
                     f"e.g. {missing[:3]}")
        keyf = lambda q: grp[q]
    elif how == "identical":
        keyf = lambda q: query_signature(by_q[q])
    elif how == "profile":
        keyf = lambda q: profile_signature(by_q[q])
    else:
        return rows, {q: 1 for q in by_q}, {q: [q] for q in by_q}

    members = {}
    for q in sorted(by_q):
        members.setdefault(keyf(q), []).append(q)

    kept, counts, member_of = [], {}, {}
    for _, qs in members.items():
        rep = qs[0]
        kept.extend(by_q[rep])
        counts[rep] = len(qs)
        member_of[rep] = qs
    print(f"collapsed {len(by_q)} queries -> {len(members)} haplotypes "
          f"(largest: {max(len(v) for v in members.values())} queries)")
    return kept, counts, member_of


def best_per_category(rows, pilots, passengers, rank, top_n=1):
    """The top_n HSPs per query per category (pilot / passenger / other).
    top_n=1 is the single best; larger values show the similarity landscape
    instead of only its extremum. top_n=0 keeps every HSP."""
    score = (lambda r: (r["bitscore"], r["length"])) if rank == "bitscore" \
        else (lambda r: (r["length"], r["bitscore"]))
    groups = {}
    for r in rows:
        cat, _ = classify(r["sseqid"], pilots, passengers)
        groups.setdefault((r["qseqid"], cat), []).append(r)
    out = []
    for key, rs in groups.items():
        rs.sort(key=score, reverse=True)
        out.extend(rs if top_n == 0 else rs[:top_n])
    return out


def dedup_rows(rows, how, rank):
    """Collapse HSPs so one genomic copy, one family or one query is not
    counted many times. 'none' keeps every HSP.
    rank decides which HSP represents each group: 'bitscore' or 'length'."""
    if how == "none":
        return rows
    score = (lambda r: (r["bitscore"], r["length"])) if rank == "bitscore" \
        else (lambda r: (r["length"], r["bitscore"]))
    best = {}
    for r in rows:
        if how == "query":
            key = r["qseqid"]
        elif how == "query-subject":
            key = (r["qseqid"], r["sseqid"])
        else:                                  # query-family
            key = (r["qseqid"], family_of(r["sseqid"]) or r["sseqid"])
        if key not in best or score(r) > score(best[key]):
            best[key] = r
    return list(best.values())


def classify(sseqid, pilots, passengers):
    fam = family_of(sseqid)
    if fam is None:
        return "other", None
    if fam in pilots:
        return "pilot", fam
    if fam in passengers:
        return "passenger", fam
    return "other", fam


def read_blast(path, min_aln, min_pident):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            f = line.split("\t")
            if len(f) < 12:
                continue
            try:
                r = dict(zip(COLS, f[:12]))
                r["qlen"] = int(f[12]) if len(f) >= 13 and f[12].isdigit() else None
                r["slen"] = int(f[13]) if len(f) >= 14 and f[13].isdigit() else None
                r["qseq"] = f[14] if len(f) >= 16 else None
                r["sseq"] = f[15] if len(f) >= 16 else None
                r["pident"] = float(r["pident"])
                r["length"] = int(r["length"])
                r["bitscore"] = float(r["bitscore"])
                r["evalue"] = float(r["evalue"])
                r["qstart"] = int(r["qstart"])
                r["qend"] = int(r["qend"])
                r["sstart"] = int(r["sstart"])
                r["send"] = int(r["send"])
            except ValueError:
                continue          # header line or junk
            if r["length"] < min_aln or r["pident"] < min_pident:
                continue
            rows.append(r)
    if not rows:
        sys.exit(f"no HSPs passed the filters in {path}")
    return rows


# --------------------------------------------------------------------------- #
def load_labels(path):
    """TSV amplicon<TAB>label (e.g. the full output of
    make_rows_from_phenotypes.py without --one-per-type)."""
    import re
    pref = re.compile(r"^\d{2}-")
    d = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0].strip() and not f[0].startswith("#"):
                lab = f[1].strip()
                for k in (f[0].strip(), pref.sub("", f[0].strip())):
                    d[k.lower()] = lab
    return d


def label_for(rep, member_of, labels):
    """Label text for a collapsed point: the distinct labels of its members,
    with the shared II prefix dropped so the plot reads A, B, C ..."""
    import re
    pref = re.compile(r"^\d{2}-")
    seen = []
    for q in (member_of or {}).get(rep, [rep]):
        for k in (q, pref.sub("", q)):
            lab = labels.get(k.lower())
            if lab and lab not in seen:
                seen.append(lab)
            if lab:
                break
    if not seen:
        return None
    short = [re.sub(r"^II", "", x) or x for x in sorted(seen)]
    return "/".join(short)


def draw_scatter(ax, rows, pilots, passengers, logx, medians=False,
                 counts=None, evalue_fill=False, fig=None,
                 evalue_cut=None, open_marker="o", halo=True,
                 legend_counts=False, annot=None, annot_per="profile",
                 annot_cat="all", legend_out=False, legend_items="all"):
    tally = {"pilot": 0, "passenger": 0, "other": 0}

    norm = None
    n_sig = sum(1 for r in rows if evalue_cut is not None and r["evalue"] <= evalue_cut)
    if evalue_fill and evalue_cut is None:
        vals = [neglog10_evalue(r["evalue"]) for r in rows]
        norm = Normalize(vmin=min(vals), vmax=max(vals))

    for r in rows:
        cat, _ = classify(r["sseqid"], pilots, passengers)
        tally[cat] += 1
        n = (counts or {}).get(r["qseqid"], 1)
        size = 34 if n == 1 else 34 + 26 * (n ** .5)
        SOURCE_ROWS.append({
            "panel": "scatter", "query": r["qseqid"], "subject": r["sseqid"],
            "family": family_of(r["sseqid"]), "category": cat,
            "aln_length_bp": r["length"], "pct_identity": r["pident"],
            "evalue": r["evalue"], "bitscore": r["bitscore"],
            "queries_collapsed": n,
            "above_evalue_cut": bool(evalue_cut is not None
                                     and r["evalue"] > evalue_cut)})
        if evalue_cut is not None:
            sig = r["evalue"] <= evalue_cut
            pc = ax.scatter(r["length"], r["pident"], s=size,
                            c=[COL[cat]] if sig else ["white"],
                            marker="o" if sig else open_marker,
                            edgecolor=COL[cat], linewidth=1.4,
                            alpha=1.0,
                            zorder=ZORD[cat] + (4 if sig else 0))
            if halo:
                pc.set_path_effects([pe.withStroke(linewidth=3.2,
                                                   foreground="white"),
                                     pe.Normal()])
        elif evalue_fill:
            ax.scatter(r["length"], r["pident"], s=size,
                       c=[EVAL_CMAP(norm(neglog10_evalue(r["evalue"])))],
                       edgecolor=COL[cat], linewidth=1.4,
                       alpha=.95, zorder=ZORD[cat])
        else:
            ax.scatter(r["length"], r["pident"], s=size,
                       c=COL[cat], edgecolor="white", linewidth=.5,
                       alpha=.9, zorder=ZORD[cat])

    if annot:
        # one label per query per category, so each letter appears once in
        # the pilot cluster, once in the passenger cluster and once in other
        best = {}
        for r in rows:
            key = (r["qseqid"], classify(r["sseqid"], pilots, passengers)[0])
            if key not in best or r["length"] > best[key]["length"]:
                best[key] = r
        if annot_cat and annot_cat != "all":
            best = {k: v for k, v in best.items() if k[1] == annot_cat}

        if annot_per == "category":
            # one label per cluster: the point standing for the most amplicons
            per_cat = {}
            for (q, cat), r in best.items():
                if not annot.get(q):
                    continue
                score = ((counts or {}).get(q, 1), r["length"])
                if cat not in per_cat or score > per_cat[cat][0]:
                    per_cat[cat] = (score, r, q)
            pending_labels = [(r["length"], r["pident"], annot[q])
                              for _s, r, q in per_cat.values()]
        else:
            # one label per (category, letter): several collapsed profiles can
            # share a genotype, and the same letter twice in one cluster is
            # noise rather than information
            uniq = {}
            for (q, cat), r in best.items():
                txt = annot.get(q)
                if not txt:
                    continue
                score = ((counts or {}).get(q, 1), r["length"])
                if (cat, txt) not in uniq or score > uniq[(cat, txt)][0]:
                    uniq[(cat, txt)] = (score, r, txt)
            pending_labels = [(r["length"], r["pident"], txt)
                              for _s, r, txt in uniq.values()]

    _place = pending_labels if annot else []

    if medians:
        by_cat = {}
        for r in rows:
            by_cat.setdefault(classify(r["sseqid"], pilots, passengers)[0], []).append(r)
        for c, rs in by_cat.items():
            mx = sorted(r["length"] for r in rs)[len(rs) // 2]
            my = sorted(r["pident"] for r in rs)[len(rs) // 2]
            ax.axvline(mx, color=COL[c], linewidth=.8, linestyle=":", alpha=.8, zorder=1)
            ax.axhline(my, color=COL[c], linewidth=.8, linestyle=":", alpha=.8, zorder=1)

    if logx:
        ax.set_xscale("log")
    ax.set_xlabel("alignment length (bp)")
    ax.set_ylabel("identity (%)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="both", color="#eeeeee", zorder=0)
    ax.set_axisbelow(True)

    outlined = evalue_fill or evalue_cut is not None
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=7,
                      markerfacecolor="white" if outlined else COL[c],
                      markeredgecolor=COL[c] if outlined else "white",
                      markeredgewidth=1.4 if outlined else .5,
                      label=(f"{lab} (n = {tally[c]})" if legend_counts
                             else lab))
               for c, lab in (("pilot", "pilot (fam_" + ",".join(sorted(pilots)) + ")"),
                              ("passenger",
                               "passenger (fam_" + ",".join(sorted(passengers)) + ")"
                               if len(passengers) <= 2 else "passenger"),
                              ("other", "other TE family"))]
    if evalue_cut is not None and legend_items != "families":
        handles += [
            Line2D([], [], marker="o", linestyle="none", markersize=7,
                   markerfacecolor="#777777", markeredgecolor="#777777",
                   markeredgewidth=1.4,
                   label=(f"E \u2264 {evalue_cut:g}  (n = {n_sig})"
                          if legend_counts else f"E \u2264 {evalue_cut:g}")),
            Line2D([], [], marker=open_marker, linestyle="none", markersize=7,
                   markerfacecolor="white", markeredgecolor="#777777",
                   markeredgewidth=1.4,
                   label=(f"E > {evalue_cut:g}  (n = {len(rows) - n_sig})"
                          if legend_counts else f"E > {evalue_cut:g}"))]

    ttl = "outline" if evalue_fill else None
    if legend_out == "none":
        pass
    elif legend_out == "below":
        ax.legend(handles=handles, frameon=False, fontsize=8,
                  loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=3,
                  columnspacing=1.0, handletextpad=.4,
                  title=ttl, title_fontsize=8)
    elif legend_out in ("right", True):
        ax.legend(handles=handles, frameon=False, fontsize=8,
                  loc="upper left", bbox_to_anchor=(1.01, 1.0),
                  title=ttl, title_fontsize=8)
    else:
        ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower right",
                  title=ttl, title_fontsize=8)

    if _place:
        # greedy placement: first candidate offset that clears the labels
        # already placed, measured in display coordinates
        f = ax.get_figure()
        f.canvas.draw()
        tr = ax.transData
        cands = [(9, 7), (-9, 7), (9, -13), (-9, -13), (0, 15), (0, -19),
                 (18, 0), (-18, 0), (16, 12), (-16, 12), (16, -16), (-16, -16),
                 (26, 6), (-26, 6)]
        dpi = f.dpi / 72.0
        placed = []
        for x, y, txt in sorted(_place, key=lambda t: (-t[0], -t[1])):
            px, py = tr.transform((x, y))
            w = (6.2 * len(txt) + 3) * dpi
            h = 10.5 * dpi
            best_box, best_cost = None, None
            for dx, dy in cands:
                bx, by = px + dx * dpi, py + dy * dpi
                box = (bx - w / 2, by - h / 2, bx + w / 2, by + h / 2)
                cost = sum(max(0, min(box[2], o[2]) - max(box[0], o[0])) *
                           max(0, min(box[3], o[3]) - max(box[1], o[1]))
                           for o in placed)
                if cost == 0:
                    best_box, best_cost = (dx, dy, box), 0
                    break
                if best_cost is None or cost < best_cost:
                    best_box, best_cost = (dx, dy, box), cost
            dx, dy, box = best_box
            placed.append(box)
            ax.annotate(txt, (x, y), textcoords="offset points",
                        xytext=(dx, dy), ha="center", va="center",
                        fontsize=8, fontweight="bold", color="#333333",
                        zorder=10)

    if evalue_fill and evalue_cut is None and fig is not None:
        sm = ScalarMappable(norm=norm, cmap=EVAL_CMAP)
        cb = fig.colorbar(sm, ax=ax, pad=.02, fraction=.045)
        cb.set_label("fill: $-\\log_{10}$(E-value)", fontsize=8)
        cb.ax.tick_params(labelsize=7)
    return tally


def draw_strip(ax, rows, pilots, passengers, top_other, jitter, size_by_length):
    """y = identity, x = TE family. No length axis."""
    import random
    random.seed(0)

    # group HSPs by family label
    groups = {}
    for r in rows:
        cat, fam = classify(r["sseqid"], pilots, passengers)
        key = f"family_{fam}" if fam else "unclassified"
        groups.setdefault(key, {"cat": cat, "rows": []})["rows"].append(r)

    def order_key(item):
        name, g = item
        rank = {"pilot": 0, "passenger": 1, "other": 2}[g["cat"]]
        return (rank, -len(g["rows"]), name)

    ordered = sorted(groups.items(), key=order_key)
    keep, pooled = [], []
    n_other = 0
    for name, g in ordered:
        if g["cat"] == "other":
            n_other += 1
            if n_other > top_other:
                pooled.extend(g["rows"])
                continue
        keep.append((name, g))
    if pooled:
        keep.append((f"other ({len(set(r['sseqid'] for r in pooled))} families)",
                     {"cat": "other", "rows": pooled}))

    labels = []
    for i, (name, g) in enumerate(keep):
        ys = [r["pident"] for r in g["rows"]]
        xs = [i + random.uniform(-jitter, jitter) for _ in ys]
        if size_by_length:
            sizes = [max(6, min(90, r["length"] / 6)) for r in g["rows"]]
        else:
            sizes = 30
        ax.scatter(xs, ys, s=sizes, c=COL[g["cat"]], edgecolor="white",
                   linewidth=.4, alpha=.9, zorder=ZORD[g["cat"]])
        med = sorted(ys)[len(ys) // 2]
        ax.plot([i - .32, i + .32], [med, med], color="#333333",
                linewidth=1.4, zorder=6)
        labels.append(f"{name}\n(n = {len(ys)})")

    ax.set_xticks(range(len(keep)))
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("identity to TE consensus (%)")
    ax.set_xlim(-.6, len(keep) - .4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#eeeeee", zorder=0)
    ax.set_axisbelow(True)

    handles = [Line2D([], [], marker="o", linestyle="none", markersize=7,
                      markerfacecolor=COL[c], markeredgecolor="white", label=lab)
               for c, lab in (("pilot", "pilot"), ("passenger", "passenger"),
                              ("other", "other TE family"))]
    ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower left")
    return keep


def draw_paired(ax, rows, pilots, passengers, rank, jitter, connect,
                metric="pident", show_xlabels=True):
    """One point per query in EACH of three columns: its best HSP against the
    pilot, against the passengers, and against everything else. Within-query
    comparison, so the 'other TE' column is a negative control for how much
    spurious similarity a promoter amplicon shows to an unrelated element."""
    import random
    random.seed(0)

    score = (lambda r: (r["bitscore"], r["length"])) if rank == "bitscore" \
        else (lambda r: (r["length"], r["bitscore"]))

    val = {"pident": lambda r: r["pident"],
           "length": lambda r: r["length"],
           "bitscore": lambda r: r["bitscore"]}[metric]
    ylab = {"pident": "identity of best HSP (%)",
            "length": "length of best HSP (bp)",
            "bitscore": "bitscore of best HSP"}[metric]

    cats = ["pilot", "passenger", "other"]
    best = {}                      # query -> cat -> row
    for r in rows:
        cat, _ = classify(r["sseqid"], pilots, passengers)
        d = best.setdefault(r["qseqid"], {})
        if cat not in d or score(r) > score(d[cat]):
            d[cat] = r

    queries = sorted(best)
    xs_of = {}
    for q in queries:
        off = random.uniform(-jitter, jitter)
        xs_of[q] = off

    if connect:
        for q in queries:
            pts = [(i + xs_of[q], val(best[q][c]))
                   for i, c in enumerate(cats) if c in best[q]]
            if len(pts) > 1:
                ax.plot([p[0] for p in pts], [p[1] for p in pts],
                        color="#cccccc", linewidth=.5, alpha=.7, zorder=1)

    n_missing = {}
    for i, c in enumerate(cats):
        ys = [val(best[q][c]) for q in queries if c in best[q]]
        n_missing[c] = len(queries) - len(ys)
        if not ys:
            continue
        xs = [i + xs_of[q] for q in queries if c in best[q]]
        ax.scatter(xs, ys, s=30, c=COL[c], edgecolor="white", linewidth=.4,
                   alpha=.9, zorder=ZORD[c])
        med = sorted(ys)[len(ys) // 2]
        ax.plot([i - .32, i + .32], [med, med], color="#333333",
                linewidth=1.4, zorder=6)

    labels = []
    for c in cats:
        n = len(queries) - n_missing[c]
        lab = {"pilot": "pilot\n(family_" + ",".join(sorted(pilots)) + ")",
               "passenger": "passenger\n(family_" + ",".join(sorted(passengers)) + ")",
               "other": "other TE\nfamilies"}[c]
        labels.append(f"{lab}\n(n = {n})")

    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels(labels if show_xlabels else [""] * len(cats), fontsize=8)
    ax.set_ylabel(ylab)
    ax.set_xlim(-.6, len(cats) - .4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#eeeeee", zorder=0)
    ax.set_axisbelow(True)

    for c in cats:
        if n_missing[c] and show_xlabels:
            print(f"  note: {n_missing[c]} queries have no HSP in the "
                  f"'{c}' category and are absent from that column")
    return best


def read_anchor(path, min_aln):
    """BLAST of the same queries against the MFS1 reference (gene + upstream).
    Used to orient each amplicon and to find the MFS1 start within it."""
    by_q = {}
    for r in read_blast(path, min_aln, 0.0):
        r["sstart"], r["send"] = int(r["sstart"]), int(r["send"])
        by_q.setdefault(r["qseqid"], []).append(r)
    return by_q


def aligned_blocks(h, split_gap):
    """True aligned query intervals for one HSP. Walking qseq/sseq splits the
    interval wherever the subject has a gap longer than split_gap, so a large
    insertion in the query is not reported as aligned just because one gapped
    HSP spans it. Falls back to qstart..qend when the alignment strings are
    absent."""
    if not h.get("qseq") or not h.get("sseq"):
        return [(h["qstart"], h["qend"])]
    blocks, qpos, start, gap = [], h["qstart"], None, 0
    for qc, sc in zip(h["qseq"], h["sseq"]):
        if qc == "-":                 # gap in query: subject advances only
            continue
        if sc == "-":                 # query base with no subject base
            gap += 1
            qpos += 1
            continue
        if gap > split_gap and start is not None:
            blocks.append((start, qpos - gap - 1))
            start = None
        gap = 0
        if start is None:
            start = qpos
        qpos += 1
    if start is not None:
        blocks.append((start, qpos - 1))
    return [b for b in blocks if b[1] >= b[0]]


def anchor_geometry(hsps, qlen, ref_pos, split_gap=20):
    """Return (flip, offset, aligned_intervals) in oriented query coordinates.

    flip   - amplicon is reverse-complement relative to the MFS1 reference
    offset - oriented query coordinate of reference position ref_pos
             (the MFS1 start), so x - offset is distance from the ATG
    aligned_intervals - oriented query intervals that align to the reference;
             the gaps between them are the non-MFS1 sequence, i.e. the insert
    """
    plus = sum(h["bitscore"] for h in hsps if h["sstart"] <= h["send"])
    minus = sum(h["bitscore"] for h in hsps if h["sstart"] > h["send"])
    flip = minus > plus

    def orient(x):
        return (qlen + 1 - x) if (flip and qlen) else x

    ivs = []
    for h in hsps:
        for qa, qb in aligned_blocks(h, split_gap):
            a, b = sorted((orient(qa), orient(qb)))
            ivs.append((a, b))
    ivs.sort()
    merged = []
    for a, b in ivs:
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])

    # locate ref_pos inside an HSP, else extrapolate from the nearest one
    best, bestd = None, None
    for h in hsps:
        lo, hi = sorted((h["sstart"], h["send"]))
        d = 0 if lo <= ref_pos <= hi else min(abs(ref_pos - lo), abs(ref_pos - hi))
        if bestd is None or d < bestd:
            best, bestd = h, d
    if best is None:
        return flip, None, merged
    if best["sstart"] <= best["send"]:
        qpos = best["qstart"] + (ref_pos - best["sstart"])
    else:
        qpos = best["qstart"] + (best["sstart"] - ref_pos)
    return flip, orient(qpos), merged


def load_rows_file(path, available):
    """TSV: amplicon <TAB> label. Selects and orders the rows of the map and
    renames them (e.g. to promoter genotype). Names are matched exactly, then
    with a leading NN- prefix added or removed, so 20-UX8 finds UX8."""
    import re
    pref = re.compile(r"^\d{2}-")

    def cands(n):
        n = n.strip()
        out = [n, pref.sub("", n)]
        out += [f"{p}-{pref.sub('', n)}" for p in ("20", "21", "22")]
        return out

    index = {}
    for q in available:
        for k in cands(q):
            index.setdefault(k.lower(), q)

    chosen, missing = [], []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            name = f[0].strip()
            label = f[1].strip() if len(f) > 1 and f[1].strip() else name
            hit = None
            for k in cands(name):
                if k.lower() in index:
                    hit = index[k.lower()]
                    break
            if hit is None:
                missing.append(name)
            else:
                chosen.append((hit, label))
    if missing:
        print(f"  warning: not in the BLAST table: {', '.join(missing)}")
    if not chosen:
        sys.exit("--rows matched nothing")
    return chosen


def read_fasta_simple(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


RCMAP = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn",
                      "TGCAYRMKVBHDNtgcayrmkvbhdn")


def find_primers(ref_fasta, spec, ref_pos):
    """Locate each primer in the reference, on either strand. Returns
    [(label, x, strand)] with x relative to the anchor position."""
    seqs = read_fasta_simple(ref_fasta)
    if not seqs:
        return []
    ref = next(iter(seqs.values())).upper()
    out = []
    for item in spec.split(","):
        if ":" not in item:
            continue
        label, primer = item.split(":", 1)
        primer = primer.strip().upper()
        rc = primer.translate(RCMAP)[::-1]
        i = ref.find(primer)
        strand = "+"
        if i < 0:
            i = ref.find(rc)
            strand = "-"
        if i < 0:
            print(f"  warning: primer {label} not found in the reference "
                  f"(it may lie inside the insert, which is absent from IPO323)")
            continue
        start = i + 1
        end = i + len(primer)
        anchor_x = (end if strand == "+" else start) - ref_pos
        out.append((label.strip(), (start - ref_pos), (end - ref_pos),
                    anchor_x, strand))
        print(f"  primer {label}: {start}-{end} ({strand}) = "
              f"{start - ref_pos} to {end - ref_pos} relative to the anchor")
    return out


def draw_map(ax, rows, pilots, passengers, counts, as_pct, insert=None,
             evalue_cut=None, anchor=None, ref_pos=501,
             gene_len=None, gene_name="MFS1", split_gap=20,
             show_strand=False, row_spec=None, shade_identity=False,
             primers=None, label_strains=False, legend_pos="right",
             gene_full=None, align_guides=False, gene_center=False,
             no_gene_axis=False):
    """Where along each query the HSPs fall. One row per query (or per
    collapsed representative), bars coloured by category. Hatched bars are
    above --evalue-cut."""
    by_q = {}
    for r in rows:
        by_q.setdefault(r["qseqid"], []).append(r)

    if row_spec:
        order = [q for q, _ in row_spec]
        row_label = {q: lab for q, lab in row_spec}
    else:
        order = sorted(by_q, key=lambda q: -(counts or {}).get(q, 1))
        row_label = None
    n_flip = 0
    te_edges = {"starts": [], "ends": []}
    for y, q in enumerate(order):
        qlen = next((r["qlen"] for r in by_q[q] if r["qlen"]), None)
        if as_pct and not qlen:
            sys.exit("--query-pct needs qlen in column 13 of the BLAST table")

        flip, offset, aligned = False, 0.0, None
        if anchor is not None:
            if q not in anchor:
                print(f"  warning: {q} has no hit to the MFS1 reference; "
                      f"left unoriented")
            else:
                flip, offset, aligned = anchor_geometry(anchor[q], qlen, ref_pos,
                                                        split_gap)
                if offset is None:
                    offset = 0.0
                n_flip += int(flip)

        def place(x):
            x = (qlen + 1 - x) if (flip and qlen) else x
            return x - (offset or 0.0)

        # background: MFS1-homologous stretches vs everything else
        if aligned is not None:
            lo, hi = place(1), place(qlen or 1)
            lo, hi = min(lo, hi), max(lo, hi)
            ax.barh(y, hi - lo, left=lo, height=.76, color=INSERT_BG,
                    edgecolor="none", zorder=0)
            # conserved blocks in the MFS1 purple, so they never collide with
            # the grey used for the "other TE family" category
            pid = max((h["pident"] for h in anchor.get(q, [])), default=100.0)
            frac = .90 - min(.22, max(0.0, (100 - pid) / 20) * .22) \
                if shade_identity else .90
            block = shade(MFS1_BLOCK, max(0.0, frac - .70))
            for a, b in aligned:
                a, b = (a - (offset or 0.0)), (b - (offset or 0.0))
                SOURCE_ROWS.append({
                    "panel": "map_mfs1_block", "query": q,
                    "label": (row_label or {}).get(q, q),
                    "subject": "", "family": "", "category": "MFS1 reference",
                    "x_start": min(a, b), "x_end": max(a, b),
                    "pct_identity": pid, "evalue": "",
                    "above_evalue_cut": False})
                ax.barh(y, b - a, left=min(a, b), height=.76, color=block,
                        edgecolor="none", zorder=1)
        elif qlen and not as_pct:
            ax.plot([place(1), place(qlen)], [y, y], color="#dddddd",
                    linewidth=.8, zorder=0)

        for r in sorted(by_q[q], key=lambda r: -(r["qend"] - r["qstart"])):
            cat, _ = classify(r["sseqid"], pilots, passengers)
            a, b = sorted((place(r["qstart"]), place(r["qend"])))
            if as_pct and qlen:
                a, b = 100 * a / qlen, 100 * b / qlen
            weak = evalue_cut is not None and r["evalue"] > evalue_cut
            SOURCE_ROWS.append({
                "panel": "map", "query": q,
                "label": (row_label or {}).get(q, q),
                "subject": r["sseqid"], "family": family_of(r["sseqid"]),
                "category": cat, "x_start": min(a, b), "x_end": max(a, b),
                "pct_identity": r["pident"], "evalue": r["evalue"],
                "above_evalue_cut": bool(weak)})
            # The pilot hit covers the terminal part of the same fragment the
            # passenger hit covers. Drawn over the passenger bar at half its
            # height and sharing its centre line, so the stretch where the two
            # coincide reads directly off the figure without either hiding the
            # other.
            if cat == "pilot":
                ax.barh(y, b - a, left=a, height=MAIN_H / 2,
                        color="white" if weak else COL[cat],
                        edgecolor=COL[cat], linewidth=.6,
                        hatch="///" if weak else None,
                        zorder=ZORD[cat] + 6)
            else:
                ax.barh(y, b - a, left=a, height=MAIN_H,
                        color="white" if weak else COL[cat],
                        edgecolor=COL[cat], linewidth=1.0,
                        hatch="///" if weak else None,
                        zorder=ZORD[cat] + 2)
                if cat == "passenger" and not weak:
                    te_edges["starts"].append(a)
                    te_edges["ends"].append(b)
            if show_strand and not weak and cat != "pilot":
                # orientation of this copy relative to its family consensus,
                # on the main bar only: a second arrowhead where the pilot
                # overlay ends reads as a double chevron, not as information,
                # after accounting for the amplicon's own orientation
                plus = r["sstart"] <= r["send"]
                if flip:
                    plus = not plus
                ax.plot([b if plus else a], [y],
                        marker=">" if plus else "<", markersize=3.4,
                        color=COL[cat], markeredgecolor="white",
                        markeredgewidth=.35, linestyle="none",
                        clip_on=False, zorder=ZORD[cat] + 8)

    if align_guides and te_edges:
        # the modal start and end of the passenger bars: vertical guides make
        # it obvious at a glance whether the inserts align across rows
        for xs, lab in ((te_edges["starts"], "5\u2032"),
                        (te_edges["ends"], "3\u2032")):
            if not xs:
                continue
            xm = sorted(xs)[len(xs) // 2]
            ax.axvline(xm, color=COL["passenger"], linewidth=.6,
                       linestyle=(0, (2, 2)), alpha=.75, zorder=1)

    if anchor is not None:
        # gene body as its own band above the rows, promoter running negative
        if gene_len:
            # centred on the block of rows, so the gene reads as sitting
            # beside the amplicons rather than as a header above them
            yg = (len(order) - 1) / 2 if gene_center else -1.15
            h = .5
            tip = min(gene_len * .18, 220)
            truncated = gene_full is not None and gene_full > gene_len * 1.02
            body = gene_len - tip
            ax.add_patch(Polygon(
                [(0, yg - h / 2), (body, yg - h / 2), (body, yg - h),
                 (gene_len, yg), (body, yg + h), (body, yg + h / 2),
                 (0, yg + h / 2)],
                closed=True, facecolor=GENE_COL, edgecolor="none",
                zorder=4, clip_on=False))
            ax.text(gene_len / 2, yg, gene_name, ha="center", va="center",
                    fontsize=8, color="white", zorder=5, clip_on=False)
            if truncated:
                # two slashes at the tip: the gene continues past the axis
                for dx in (-.035, -.012):
                    ax.plot([gene_len + dx * gene_len] * 2,
                            [yg - h * 1.25, yg + h * 1.25],
                            color="white", linewidth=1.1, solid_capstyle="butt",
                            zorder=6, clip_on=False)
                ax.text(gene_len * 1.02, yg + h * 1.9,
                        f"{gene_full / 1000:.1f} kb", ha="right", va="bottom",
                        fontsize=6.5, color=GENE_COL, clip_on=False, zorder=6)
            ax.axvspan(0, gene_len, color=GENE_COL, alpha=.05, zorder=0)
            ax.set_ylim(len(order) - .4,
                        -0.6 if gene_center else yg - 1.0)
        ax.axvline(0, color=GENE_COL, linewidth=1.2, zorder=3)

    for lab, pa, pb, tipx, strand in (primers or []):
        ax.axvline((pa + pb) / 2, color=PRIMER_COL, linewidth=.7,
                   linestyle=(0, (4, 3)), zorder=2)
        yp = (-0.45 if gene_len else -0.75)
        lo, hi = min(pa, pb), max(pa, pb)
        ax.annotate("", xy=(tipx, yp), xytext=(lo if strand == "+" else hi, yp),
                    arrowprops=dict(arrowstyle="-|>", color=PRIMER_COL, lw=1.6),
                    annotation_clip=False, zorder=6)
        ax.text((lo + hi) / 2, yp - .30, lab, ha="center", va="bottom",
                fontsize=7.5, color=PRIMER_COL, clip_on=False, zorder=6)
        print(f"  oriented against the MFS1 reference; {n_flip} of {len(order)} "
              f"queries reverse-complemented")

    n = (counts or {})
    if row_label:
        labels = [(f"{row_label[q]}   {q}" if label_strains
                   else row_label[q]) for q in order]
    else:
        labels = [f"{q}  (n = {n.get(q, 1)})" if n.get(q, 1) > 1 else q
                  for q in order]

    if insert:
        a, b = insert
        ax.axvspan(a, b, color=GENE_COL, alpha=.08, zorder=0)
        for x in (a, b):
            ax.axvline(x, color=GENE_COL, linewidth=.8, linestyle="--", zorder=1)

    if anchor is not None and gene_len and no_gene_axis:
        # the gene body is a schematic, not a measured track: stop the scale
        # and the spine at the MFS1 start so no coordinate runs under it
        lo = ax.get_xlim()[0]
        ax.set_xticks([t for t in ax.get_xticks() if lo <= t <= 0])
        ax.spines["bottom"].set_bounds(lo, 0)

    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(labels, fontsize=7.5)
    if not (anchor is not None and gene_len):
        ax.invert_yaxis()
    if anchor is not None:
        ax.set_xlabel("position relative to MFS1 start (bp)")
    else:
        ax.set_xlabel("position along query (% of length)" if as_pct
                      else "position along query (bp)")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#eeeeee", zorder=0)
    ax.set_axisbelow(True)

    handles = [Line2D([], [], marker="_" if c == "pilot" else "s",
                      linestyle="none",
                      markersize=9 if c == "pilot" else 8,
                      markerfacecolor=COL[c], markeredgecolor=COL[c],
                      markeredgewidth=2.2 if c == "pilot" else .8,
                      label=(f"{c} (overlaid)" if c == "pilot" else c))
               for c in ("pilot", "passenger", "other")]
    if evalue_cut is not None:
        handles.append(Line2D([], [], marker="s", linestyle="none", markersize=8,
                              markerfacecolor="white", markeredgecolor="#777777",
                              label=f"E > {evalue_cut:g}"))
    if show_strand:
        handles.append(Line2D([], [], marker=">", linestyle="none", markersize=7,
                              markerfacecolor="#999999", markeredgecolor="white",
                              label="orientation vs consensus"))
    if anchor is not None:
        handles += [
            Line2D([], [], marker="s", linestyle="none", markersize=8,
                   markerfacecolor=MFS1_BLOCK, markeredgecolor="#9fb4c4",
                   label="aligns to MFS1 locus"),
            Line2D([], [], marker="s", linestyle="none", markersize=8,
                   markerfacecolor=INSERT_BG, markeredgecolor="#cccccc",
                   label="insert (no MFS1 homology)"),
            Line2D([], [], color=GENE_COL, linewidth=1.2, label="MFS1 start")]
    if legend_pos == "none":
        pass
    elif legend_pos == "below":
        ax.legend(handles=handles, frameon=False, fontsize=8,
                  loc="upper center", bbox_to_anchor=(0.5, -0.38),
                  ncol=3, columnspacing=1.0, handletextpad=.4)
    else:
        ax.legend(handles=handles, frameon=False, fontsize=8,
                  loc="upper left", bbox_to_anchor=(1.01, 1.0))


def draw_legend_only(ax, pilots, passengers, evalue_cut, open_marker,
                     ncol=0, items="all", strand=False):
    """The shared category key as a panel of its own, so two panels that use
    the same colours can sit under one legend instead of carrying one each."""
    ax.axis("off")
    handles = [Line2D([], [], marker="_" if c == "pilot" else "s",
                      linestyle="none",
                      markersize=9 if c == "pilot" else 8,
                      markerfacecolor=COL[c], markeredgecolor=COL[c],
                      markeredgewidth=2.2 if c == "pilot" else .8, label=lab)
               for c, lab in (("pilot", "pilot (fam_"
                               + ",".join(sorted(pilots)) + ", overlaid)"),
                              ("passenger", "passenger (fam_"
                               + ",".join(sorted(passengers)) + ")"),
                              ("other", "other TE family"))]
    if evalue_cut is not None and items != "families":
        handles += [
            Line2D([], [], marker="o", linestyle="none", markersize=7,
                   markerfacecolor="#777777", markeredgecolor="#777777",
                   label=f"E \u2264 {evalue_cut:g}"),
            Line2D([], [], marker=open_marker, linestyle="none", markersize=7,
                   markerfacecolor="white", markeredgecolor="#777777",
                   markeredgewidth=1.4, label=f"E > {evalue_cut:g}")]
    if strand:
        handles.append(Line2D([], [], marker=">", linestyle="none",
                              markersize=6, markerfacecolor="#777777",
                              markeredgecolor="white", markeredgewidth=.35,
                              label="orientation vs consensus"))
    handles += [
        Line2D([], [], marker="s", linestyle="none", markersize=8,
               markerfacecolor=MFS1_BLOCK, markeredgecolor="#9fb4c4",
               label="aligns to MFS1 locus"),
        Line2D([], [], marker="s", linestyle="none", markersize=8,
               markerfacecolor=INSERT_BG, markeredgecolor="#cccccc",
               label="insert (no MFS1 homology)"),
        Line2D([], [], color=GENE_COL, linewidth=1.2, label="MFS1 start")]
    ax.legend(handles=handles, frameon=False, fontsize=8, loc="center",
              ncol=ncol or len(handles), columnspacing=1.1, handletextpad=.4,
              borderpad=0, borderaxespad=0)
    return handles


def draw_tiles(ax, rows, pilots, passengers, per_row, label_queries):
    # best hit per query by bitscore
    best = {}
    for r in rows:
        q = r["qseqid"]
        if q not in best or r["bitscore"] > best[q]["bitscore"]:
            best[q] = r
    queries = sorted(best)

    nrow = ceil(len(queries) / per_row)
    cats = {"pilot": 0, "passenger": 0, "other": 0}
    fams = {}

    for i, q in enumerate(queries):
        cat, fam = classify(best[q]["sseqid"], pilots, passengers)
        cats[cat] += 1
        if fam:
            fams[fam] = fams.get(fam, 0) + 1
        row, col = divmod(i, per_row)
        y = nrow - 1 - row
        ax.add_patch(Rectangle((col, y), .9, .9, facecolor=COL[cat],
                               edgecolor="white", linewidth=.6))
        if label_queries:
            ax.text(col + .45, y + .45, q, ha="center", va="center",
                    fontsize=4.5, color="white")

    ax.set_xlim(-.3, per_row + .3)
    ax.set_ylim(-.3, nrow + .3)
    ax.set_aspect("equal")
    ax.axis("off")

    top = sorted(fams.items(), key=lambda kv: -kv[1])
    subtitle = ", ".join(f"family_{f}: {n}" for f, n in top[:4])
    ax.set_title(f"best hit per amplicon (n = {len(queries)})   —   {subtitle}",
                 fontsize=8, loc="left", pad=6)
    return cats, fams


# --------------------------------------------------------------------------- #
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--blast", default=None,
                   help="BLAST table; not needed with --mode legend")
    p.add_argument("--out", required=True)
    p.add_argument("--mode",
                   choices=["scatter", "strip", "paired", "map", "tiles",
                            "both", "legend"],
                   default="strip",
                   help="legend: draw only the shared category key, as a "
                        "panel to place under the panels that use it")
    p.add_argument("--legend-ncol", type=int, default=0,
                   help="legend mode: columns (default: one row)")
    p.add_argument("--pilot", default="1058",
                   help="comma-separated autonomous family numbers")
    p.add_argument("--passenger", default="148,164,1222",
                   help="comma-separated non-autonomous family numbers")
    p.add_argument("--collapse", choices=["none", "identical", "profile"], default="none",
                   help="collapse queries whose BLAST output is identical "
                        "(identical = every HSP matches, coordinates included; "
                        "profile = best hit per family matches, coordinates ignored)")
    p.add_argument("--groups", default=None,
                   help="TSV query<TAB>haplotype; one point per haplotype. "
                        "Overrides --collapse. Use the haplotype assignment "
                        "from insert_vs_phenotype.py rather than an ad-hoc cutoff.")
    p.add_argument("--dedup", choices=["none", "query", "query-subject", "query-family"],
                   default="query-family",
                   help="collapse multiple HSPs to the best one per query+subject "
                        "per query+family (default), or a single HSP per query")
    p.add_argument("--rank", choices=["bitscore", "length"], default="bitscore",
                   help="which HSP represents each dedup group "
                        "(--rank length = keep the longest)")
    p.add_argument("--min-aln", type=int, default=0)
    p.add_argument("--min-pident", type=float, default=0.0)
    p.add_argument("--top-other", type=int, default=4,
                   help="strip mode: show this many unclassified families individually, pool the rest")
    p.add_argument("--jitter", type=float, default=0.14)
    p.add_argument("--per-category", action="store_true",
                   help="scatter/strip: keep one HSP per query per category "
                        "(pilot/passenger/other), the same selection --mode paired uses")
    p.add_argument("--top-n", type=int, default=1,
                   help="with --per-category: how many HSPs to keep per query "
                        "per category (1 = best only, 0 = all)")
    p.add_argument("--size-by-count", action="store_true",
                   help="scatter: scale each point by how many amplicons "
                        "collapsed into it (needs --collapse or --groups)")
    p.add_argument("--evalue-cut", type=float, default=None,
                   help="scatter: fill points with E <= this, leave the rest "
                        "open (e.g. 1e-5). Overrides --evalue-fill.")
    p.add_argument("--open-marker", default="o",
                   choices=["o", "s", "D", "X", "v"],
                   help="marker for points above --evalue-cut; a shape other "
                        "than o stops overlapping rings reading as filled")
    p.add_argument("--no-halo", action="store_true",
                   help="turn off the white separating outline around markers")
    p.add_argument("--evalue-fill", action="store_true",
                   help="scatter: fill colour = -log10(E-value), outline = pilot/passenger/other")
    p.add_argument("--anchor-blast", default=None,
                   help="map mode: BLAST table of the same queries against the "
                        "MFS1 reference. Orients each amplicon 5\u2032\u21923\u2032 and "
                        "separates MFS1-homologous sequence from the insert.")
    p.add_argument("--gene-length", type=int, default=None,
                   help="map mode: draw the gene body from 0 to this length on "
                        "the right. Default: slen - anchor-ref-pos + 1")
    p.add_argument("--gene-name", default="MFS1")
    p.add_argument("--gene-center", action="store_true",
                   help="map mode: put the gene arrow at the vertical centre "
                        "of the rows instead of above them")
    p.add_argument("--no-gene-axis", action="store_true",
                   help="map mode: end the x scale and the axis line at the "
                        "gene start, so no bp coordinates run under the gene")
    p.add_argument("--source-data", default=None,
                   help="write the plotted values (one row per drawn point or "
                        "bar) to this TSV")
    p.add_argument("--align-guides", action="store_true",
                   help="map mode: dashed verticals at the modal 5\u2032 and "
                        "3\u2032 edges of the passenger hits, so whether the "
                        "inserts align across rows is visible at a glance")
    p.add_argument("--label-strains", action="store_true",
                   help="map mode: put the amplicon name next to the row label")
    p.add_argument("--primers", default=None,
                   help="map mode: comma-separated label:SEQUENCE pairs, "
                        "located in --ref-fasta on either strand")
    p.add_argument("--ref-fasta", default=None,
                   help="the MFS1 reference FASTA used for --anchor-blast")
    p.add_argument("--rows", default=None,
                   help="map mode: TSV of amplicon<TAB>label giving exactly "
                        "which rows to draw, in order (e.g. one per PMFS1 type)")
    p.add_argument("--shade-identity", action="store_true",
                   help="map mode: shade the conserved blocks by percent "
                        "identity to the MFS1 reference")
    p.add_argument("--show-strand", action="store_true",
                   help="map mode: mark the TE hit strand with a chevron")
    p.add_argument("--anchor-ref-pos", type=int, default=501,
                   help="position of the MFS1 start within that reference "
                        "(501 if the reference is MFS1 plus 500 bp upstream)")
    p.add_argument("--anchor-min-aln", type=int, default=100)
    p.add_argument("--anchor-split-gap", type=int, default=20,
                   help="treat a subject gap longer than this as unaligned "
                        "(needs qseq sseq as columns 15-16 of the anchor table)")
    p.add_argument("--query-pct", action="store_true",
                   help="map mode: x axis as percent of each query length "
                        "(needs qlen as column 13)")
    p.add_argument("--insert", default=None,
                   help="map mode: shade this region, e.g. 380:740")
    p.add_argument("--medians", action="store_true",
                   help="scatter: dotted median lines per category")
    p.add_argument("--metric",
                   choices=["pident", "length", "bitscore", "both"],
                   default="pident",
                   help="paired mode: what to put on y. 'both' stacks identity over length")
    p.add_argument("--connect", action="store_true",
                   help="paired mode: join each query across the three columns")
    p.add_argument("--size-by-length", action="store_true",
                   help="strip mode: scale point area by alignment length")
    p.add_argument("--per-row", type=int, default=20,
                   help="tiles per row in the tile strip")
    p.add_argument("--label-queries", action="store_true",
                   help="write the query name inside each tile")
    p.add_argument("--logx", action="store_true",
                   help="log x-axis on the scatter (use if hits span orders of magnitude)")
    p.add_argument("--annotate", default=None,
                   help="scatter: TSV amplicon<TAB>label; writes the label "
                        "(II prefix dropped) next to each point")
    p.add_argument("--annotate-per", choices=["profile", "category"],
                   default="profile",
                   help="profile: label every point; category: one label per "
                        "cluster, on the point standing for the most amplicons")
    p.add_argument("--annotate-category",
                   choices=["all", "pilot", "passenger", "other"],
                   default="all",
                   help="restrict the labels to one cluster, so each profile "
                        "is named exactly once")
    p.add_argument("--legend-out", action="store_true",
                   help="scatter: shorthand for --legend-pos right")
    p.add_argument("--legend-items", choices=["all", "families"], default="all",
                   help="families: show only pilot/passenger/other, leaving "
                        "the E-value distinction to the caption. Keeps the "
                        "legend to one short row in a narrow panel.")
    p.add_argument("--legend-pos", default=None,
                   choices=["in", "right", "below", "none"],
                   help="where the category legend goes. Default: 'in' for "
                        "the scatter, 'right' for the map. 'none' is useful "
                        "when a neighbouring panel already carries the same "
                        "colour key, which the map and the scatter now do.")
    p.add_argument("--legend-counts", action="store_true",
                   help="include (n = ...) in the scatter legend labels")
    p.add_argument("--subtitle", action="store_true",
                   help="write the haplotype/amplicon counts above the panel")
    p.add_argument("--title", default=None)
    p.add_argument("--figsize", default=None,
                   help="override the figure size, in inches, as WxH "
                        "(e.g. 7.1x2.4). Use it to make a panel fit its slot "
                        "in a composed figure. The .svg extension on --out "
                        "writes vector SVG.")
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
    if a.mode != "legend" and not a.blast:
        p.error("--blast is required except with --mode legend")

    if a.style == "nature":
        nature_fonttype(a.text, a.font)

    legend_pos = a.legend_pos or ("right" if a.legend_out else None)

    # The size must be known before anything is drawn: matplotlib lays text
    # out in absolute points, so resizing a finished figure shrinks the axes
    # without shrinking the labels, and they collide.
    FS = None
    if a.figsize:
        try:
            FS = tuple(float(v) for v in
                       a.figsize.lower().replace(",", "x").split("x"))
        except ValueError:
            sys.exit("--figsize wants WxH in inches, e.g. 7.1x2.4")
        if len(FS) != 2:
            sys.exit("--figsize wants WxH in inches, e.g. 7.1x2.4")

    pilots = {x.strip() for x in a.pilot.split(",") if x.strip()}
    passengers = {x.strip() for x in a.passenger.split(",") if x.strip()}
    rows = [] if a.mode == "legend" else read_blast(a.blast, a.min_aln,
                                                    a.min_pident)
    if a.mode == "legend":
        n_raw = n_q_raw = 0
        members = member_of = {}
    if a.mode != "legend":
        n_raw = len(rows)
        n_q_raw = len({r["qseqid"] for r in rows})
        rows, members, member_of = collapse_queries(rows, a.collapse, a.groups)
    if a.mode == "legend":
        pass
    elif a.per_category:
        rows = best_per_category(rows, pilots, passengers, a.rank, a.top_n)
        nq = len({r["qseqid"] for r in rows})
        print(f"per-category (top_n={a.top_n}): {len(rows)} HSPs from {nq} queries "
              f"= {len(rows) / nq:.1f} per query")
    else:
        rows = dedup_rows(rows, a.dedup, a.rank)
        if a.dedup != "none":
            print(f"dedup={a.dedup} by {a.rank}: {n_raw} HSPs -> {len(rows)} retained")

    if a.mode == "legend":
        fig, ax = plt.subplots(figsize=FS or (5.4, 0.35))
        draw_legend_only(ax, pilots, passengers, a.evalue_cut, a.open_marker,
                         a.legend_ncol, a.legend_items, a.show_strand)
        axes = [ax]
    elif a.mode == "map":
        row_spec = load_rows_file(a.rows, {r["qseqid"] for r in rows}) if a.rows else None
        nrow = len(row_spec) if row_spec else len({r["qseqid"] for r in rows})
        ins = tuple(float(x) for x in a.insert.split(":")) if a.insert else None
        fig, ax = plt.subplots(
            figsize=FS or (7.2, max(2.0, .28 * nrow + 1.5)))
        anc = read_anchor(a.anchor_blast, a.anchor_min_aln) if a.anchor_blast else None
        glen = a.gene_length
        if anc and glen is None:
            slens = [h["slen"] for hs in anc.values() for h in hs if h.get("slen")]
            if slens:
                glen = max(slens) - a.anchor_ref_pos + 1
        gfull = None
        if anc:
            slens = [h["slen"] for hs in anc.values() for h in hs
                     if h.get("slen")]
            if slens:
                gfull = max(slens) - a.anchor_ref_pos + 1
        draw_map(ax, rows, pilots, passengers, members, a.query_pct, ins,
                 a.evalue_cut, anc, a.anchor_ref_pos, glen, a.gene_name,
                 a.anchor_split_gap, a.show_strand,
                 row_spec, a.shade_identity,
                 find_primers(a.ref_fasta, a.primers, a.anchor_ref_pos)
                 if (a.primers and a.ref_fasta) else None,
                 a.label_strains, legend_pos or "right", gfull,
                 a.align_guides, a.gene_center, a.no_gene_axis)
        axes = [ax]
    elif a.mode == "paired":
        if a.metric == "both":
            fig, axes = plt.subplots(2, 1, figsize=FS or (4.6, 7.0),
                                     sharex=True,
                                     gridspec_kw={"hspace": .12})
            draw_paired(axes[0], rows, pilots, passengers, a.rank, a.jitter,
                        a.connect, metric="pident", show_xlabels=False)
            draw_paired(axes[1], rows, pilots, passengers, a.rank, a.jitter,
                        a.connect, metric="length", show_xlabels=True)
        else:
            fig, ax = plt.subplots(figsize=FS or (4.6, 4.2))
            draw_paired(ax, rows, pilots, passengers, a.rank, a.jitter,
                        a.connect, metric=a.metric)
            axes = [ax]
    elif a.mode == "strip":
        nfam = len({classify(r["sseqid"], pilots, passengers)[1] for r in rows})
        fig, ax = plt.subplots(
            figsize=FS or (1.15 * min(nfam, a.top_other + 5) + 1.4, 4.0))
        draw_strip(ax, rows, pilots, passengers, a.top_other, a.jitter, a.size_by_length)
        axes = [ax]
    elif a.mode == "scatter":
        fig, ax = plt.subplots(figsize=FS or (5.2, 4.0))
        draw_scatter(ax, rows, pilots, passengers, a.logx, a.medians,
                     members if a.size_by_count else None, a.evalue_fill, fig,
                     a.evalue_cut, a.open_marker, not a.no_halo,
                     a.legend_counts,
                     {rep: label_for(rep, member_of, load_labels(a.annotate))
                      for rep in {r['qseqid'] for r in rows}}
                     if a.annotate else None, a.annotate_per,
                     a.annotate_category, legend_pos or "in", a.legend_items)
        axes = [ax]
    elif a.mode == "tiles":
        nq = len({r["qseqid"] for r in rows})
        nrow = ceil(nq / a.per_row)
        fig, ax = plt.subplots(
            figsize=FS or (0.42 * a.per_row, 0.42 * nrow + 0.9))
        draw_tiles(ax, rows, pilots, passengers, a.per_row, a.label_queries)
        axes = [ax]
    else:
        nq = len({r["qseqid"] for r in rows})
        nrow = ceil(nq / a.per_row)
        h_tiles = 0.42 * nrow + 0.9
        fig, axes = plt.subplots(
            2, 1, figsize=FS or (max(5.2, 0.42 * a.per_row), 4.0 + h_tiles),
            gridspec_kw={"height_ratios": [4.0, h_tiles]})
        draw_scatter(axes[0], rows, pilots, passengers, a.logx, a.medians,
                     members if a.size_by_count else None, a.evalue_fill, fig,
                     a.evalue_cut, a.open_marker, not a.no_halo,
                     a.legend_counts, None, "profile", "all",
                     legend_pos or "in", a.legend_items)
        draw_tiles(axes[1], rows, pilots, passengers, a.per_row, a.label_queries)

    if a.subtitle and (a.collapse != "none" or a.groups) \
            and a.mode in ("strip", "scatter", "paired"):
        n_hap = len({r["qseqid"] for r in rows})
        axes[0].set_title(f"{n_hap} unique insert haplotypes from {n_q_raw} amplicons",
                          fontsize=8, loc="left", pad=6)

    if a.title:
        fig.suptitle(a.title, fontsize=10)
    if not (a.mode == "paired" and a.metric == "both"):
        fig.tight_layout()
    if a.style == "nature":
        nature_style(fig, family=a.font)
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    print(f"wrote {a.out}")

    if a.source_data:
        if not SOURCE_ROWS:
            print(f"  WARNING: nothing was recorded for {a.source_data}; "
                  f"--mode {a.mode} draws no points or bars")
        else:
            import csv
            # Ordered union, not the first row's keys: in --mode both the
            # scatter and map rows carry different fields, and taking one
            # row's keys would drop the other's columns without a word.
            keys = []
            for row in SOURCE_ROWS:
                for k in row:
                    if k not in keys:
                        keys.append(k)
            with open(a.source_data, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t",
                                   extrasaction="ignore")
                w.writeheader()
                for row in SOURCE_ROWS:
                    w.writerow({k: row.get(k, "") for k in keys})
            n_q = len({r["query"] for r in SOURCE_ROWS})
            print(f"  source data -> {a.source_data}  "
                  f"({len(SOURCE_ROWS)} drawn element(s), {n_q} quer(y/ies))")

    if a.mode == "legend":
        return
    # console summary
    cats = {"pilot": 0, "passenger": 0, "other": 0}
    for r in rows:
        cats[classify(r["sseqid"], pilots, passengers)[0]] += 1
    tot = sum(cats.values())
    print(f"\nHSPs: {tot}")
    for c in ("pilot", "passenger", "other"):
        print(f"  {c:<10} {cats[c]:>5}  ({cats[c]/tot:.3f})")


if __name__ == "__main__":
    main()