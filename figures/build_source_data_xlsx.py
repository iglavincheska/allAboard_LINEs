#!/usr/bin/env python3
"""
Build the Source Data workbooks for submission: one .xlsx per figure, one
sheet per table, plus a Contents sheet.

Nature Communications asks for "each figure or table with relevant data gets
its own sheet in an Excel file", with a 30 MB per-file and 150 MB combined
limit.  This reads the release tree's per-figure source data and emits that
shape, leaving anything too large out of the workbook and naming it in
Contents so a reader knows where it lives instead.

    python3 build_source_data_xlsx.py
    python3 build_source_data_xlsx.py --max-mb 8 --doi 10.5281/zenodo.1234567

Reads  <release>/zenodo/source_data/<Fig>/*.tsv
Writes <release>/zenodo/source_data/<Fig>/SourceData_<Fig>.xlsx
       <release>/zenodo/source_data/CONTENTS.tsv

so each figure's directory holds its tables and the workbook of the same
tables side by side.  --out <dir> instead puts every workbook in one flat
directory, if a journal asks for them that way.
"""
import argparse
import os
import re
import sys

import pandas as pd

# Excel's own limits, not ours.
SHEET_MAX = 31
SHEET_BAD = re.compile(r"[\[\]:*?/\\]")
NC_FILE_MB = 30          # Nature Communications: per file
NC_TOTAL_MB = 150        # Nature Communications: all files combined

DATA_EXT = {".tsv", ".csv", ".txt"}
# <figure><panel letters>_rest.  The panel token is a short run of letters
# before the first underscore, and one table can serve several panels:
# Fig2fgh_copies_log2FC_5mC.tsv is panels f, g and h.  Bounded at 4 and
# required to end at "_" so a word like Fig2delta_... is not read as panels
# d,e,l,t; "old" is a version marker, not a panel.
FIG_TAG = re.compile(r"^((?:Supp)?Fig\d+)([a-z]{1,4})?(?=_|$)", re.I)
NOT_PANELS = {"old"}


PANEL_OK = re.compile(r"^[a-z]{1,4}$")


def panel_map(scripts_dir):
    """(figure, filename) -> {panel letters}, read from the scripts.

    The letters in a file name are historical: panels were removed and
    relettered, so Fig3d_*.tsv may now feed panel e and SuppFig8's tables are
    named for SuppFig7.  A script's panel registry says what letter a panel
    carries now, so it wins over the name.  Only the Python figures carry a
    registry this can parse -- an R figure is simply absent from the map and
    falls back to its names.  Returns ({}, {}) if the scripts cannot be read,
    which is a fallback, not an error.
    """
    if not scripts_dir or not os.path.isdir(scripts_dir):
        return {}, {}
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        from map_panels import build_map
        rows, _summary = build_map(scripts_dir)
    except Exception as e:
        print(f"  panel map unavailable ({e}); falling back to file names")
        return {}, {}
    out, stale = {}, {}
    for r in rows:
        pl = str(r["panel"]).lower()
        if not PANEL_OK.match(pl):          # "(extra ...)" or "(unused)"
            continue
        k = (r["figure"], r["file"])
        out.setdefault(k, set()).update(pl)
        if r.get("name_matches"):
            stale[k] = r["name_matches"]
    return out, stale


def panels_of(token):
    """The individual panels a token names, e.g. "fgh" -> {f, g, h}."""
    if not token or token.lower() in NOT_PANELS:
        return set()
    return set(token.lower())


def sheet_name(stem, fig, taken, panels=()):
    """A legible, unique, Excel-legal sheet name.

    The figure tag is dropped -- the workbook is already per figure -- so the
    name starts with the panel letter, which is what a reader is looking for.
    `panels` prefixes that letter when the name does not already carry it,
    which is the only way a reader of a tab strip can tell which sheet is
    which panel.
    """
    m = FIG_TAG.match(stem)
    if m and m.group(1).lower() == fig.lower():
        name = stem[len(m.group(1)):].lstrip("_")
        # when `panels` supersedes the name's own letter, drop that letter
        # rather than stack the two: bd_body_ancova, not bd_d_body_ancova.
        # The token came from FIG_TAG, so stripping it cannot eat a word.
        tok = (m.group(2) or "").lower()
        if panels and tok and name.lower().startswith(tok + "_"):
            name = name[len(tok) + 1:]
    else:
        name = stem
    name = SHEET_BAD.sub("-", name).strip()
    if len(name) <= 2:            # "a", "b_" -- say which figure it belongs to
        name = SHEET_BAD.sub("-", stem).strip()
    if panels:
        pre = "".join(sorted(panels))
        # the token has to end at a separator: "body_peaks" starts with "b"
        # but its panel is not b, and prefixing it is the whole point
        if name.lower() != pre and not name.lower().startswith(pre + "_"):
            name = f"{pre}_{name}"
    name = (name or stem)[:SHEET_MAX]
    base, n = name, 2
    while name.lower() in taken:
        suffix = f"~{n}"
        name = base[:SHEET_MAX - len(suffix)] + suffix
        n += 1
    taken.add(name.lower())
    return name


def describe(stem, fig):
    """A short human label for a table, from its file name."""
    m = FIG_TAG.match(stem)
    name = stem[len(m.group(0)):] if m else stem
    return name.lstrip("_").replace("_", " ").strip() or stem


def write_stacked(xw, sn, blocks):
    """Write `blocks` down one sheet, each under a bold label.

    One sheet per panel is what a reader of a tab strip wants, but a panel
    can be fed by more than one table and they rarely share columns, so the
    tables are stacked as separate labelled blocks with two blank rows
    between them rather than joined.  Returns the number of blocks written.
    """
    from openpyxl.styles import Font
    row = 0
    for label, t in blocks:
        t.to_excel(xw, sheet_name=sn, index=False, startrow=row + 1)
        c = xw.book[sn].cell(row=row + 1, column=1)
        c.value, c.font = label, Font(bold=True)
        row += len(t) + 4                 # label + header + data + 2 blank
    return len(blocks)


def read_table(path):
    """Tabular if it parses as TSV, else the raw lines in one column.

    A .txt that parses to a single column is prose (sessionInfo and the like),
    not a one-column table: read_csv would silently take its first line as a
    header, so it goes down the text path instead.  A .tsv or .csv with one
    column is kept as a table, because that is what it is.
    """
    prose = os.path.splitext(path)[1].lower() == ".txt"
    try:
        d = pd.read_csv(path, sep="\t", low_memory=False)
        if d.shape[1] > 1 or (d.shape[0] > 0 and not prose):
            return d, "table"
    except Exception:
        pass
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            return pd.DataFrame({"line": [l.rstrip("\n") for l in fh]}), "text"
    except OSError as e:
        return None, f"unreadable ({e})"


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default=os.path.join(
        os.path.dirname(here), "_release_final"))
    ap.add_argument("--out", default=None,
                    help="put every workbook in this one directory instead of "
                         "beside the tables it was built from")
    ap.add_argument("--max-mb", type=float, default=5.0,
                    help="leave a table out of the workbook above this size "
                         "(default 5); it is still listed in Contents")
    ap.add_argument("--doi", default=None,
                    help="Zenodo DOI to cite for the tables left out")
    ap.add_argument("--keep-cross-figure", action="store_true",
                    help="write a sheet for tables produced by another figure "
                         "too; by default Contents points at that figure's "
                         "workbook instead, which is what keeps the sheet "
                         "count near the panel count")
    ap.add_argument("--sheet-per-table", action="store_true",
                    help="one sheet per table, as before; the default is one "
                         "sheet per panel, with the tables feeding that panel "
                         "stacked on it as labelled blocks")
    ap.add_argument("--panel-map", default=None, metavar="DIR",
                    help="figure scripts to read panel assignments from "
                         "(default: the release's own scripts).  A script's "
                         "panel registry wins over the letter in a file name, "
                         "which is often one relettering behind.  Pass 'none' "
                         "to go by the names alone")
    ap.add_argument("--only", default="", help="comma-separated figure names")
    a = ap.parse_args()

    src = os.path.join(a.release, "zenodo", "source_data")
    if not os.path.isdir(src):
        sys.exit(f"not found: {src}\nRun build_release.py --apply first.")
    flat = a.out is not None
    out = a.out or src                      # in place: beside the tables
    os.makedirs(out, exist_ok=True)

    figs = sorted((d for d in os.listdir(src)
                   if os.path.isdir(os.path.join(src, d))),
                  key=lambda s: (len(s), s))
    if a.only:
        want = {w.strip() for w in a.only.split(",")}
        figs = [f for f in figs if f in want]

    pm_dir = (os.path.join(a.release, "zenodo", "scripts")
              if a.panel_map is None else a.panel_map)
    pmap, pstale = (({}, {}) if pm_dir.lower() in ("", "none")
                    else panel_map(pm_dir))
    if pmap:
        print(f"  panel assignments from {pm_dir}: "
              f"{len(pmap)} table(s) mapped to a panel")

    where = (f"Zenodo, doi:{a.doi}" if a.doi
             else "the Zenodo deposit accompanying this paper")
    rows, written = [], []
    print(f"{'FIGURE':<12}{'SHEETS':>7}{'OMITTED':>9}{'MB':>8}  "
          f"{'PANELS':<28}WORKBOOK")
    print("-" * 95)

    for fig in figs:
        d = os.path.join(src, fig)
        files = sorted(f for f in os.listdir(d)
                       if os.path.isfile(os.path.join(d, f))
                       and os.path.splitext(f)[1].lower() in DATA_EXT
                       and not f.startswith(".")
                       and f != f"SourceData_{fig}.xlsx")
        if not files:
            continue

        taken, groups, omitted = set(), {}, 0
        contents = []
        for f in files:
            p = os.path.join(d, f)
            size = os.path.getsize(p)
            stem = os.path.splitext(f)[0]
            # a file named for another figure is one this figure reads through
            # a borrowed panel function; say so rather than leaving a reader
            # to wonder why SuppFig7 tables sit in SuppFig8's workbook
            m = FIG_TAG.match(stem)
            origin = ("" if not m or m.group(1).lower() == fig.lower()
                      else f"produced by {m.group(1)}, read by {fig}")
            # the script first, the name only as a fallback
            pset = pmap.get((fig, f)) or panels_of(m.group(2) if m else None)
            pl = ",".join(sorted(pset))
            disagree = pstale.get((fig, f), "")
            if origin and not a.keep_cross_figure:
                contents.append({"panel": pl,
                                 "sheet": f"see SourceData_{m.group(1)}.xlsx",
                                 "file": f, "rows": "", "columns": "",
                                 "size_MB": round(size / 1e6, 2),
                                 "note": origin + "; not repeated here"})
                continue
            if size > a.max_mb * 1e6:
                omitted += 1
                contents.append({"panel": pl,
                                 "sheet": "(not included)", "file": f,
                                 "rows": "", "columns": "",
                                 "size_MB": round(size / 1e6, 2),
                                 "note": f"above {a.max_mb:g} MB; in {where}"
                                         + (f"; {origin}" if origin else "")})
                continue
            t, kind = read_table(p)
            if t is None:
                contents.append({"panel": pl,
                                 "sheet": "(not included)", "file": f,
                                 "rows": "", "columns": "",
                                 "size_MB": round(size / 1e6, 2),
                                 "note": kind})
                omitted += 1
                continue
            lab = "".join(sorted(pset))
            if a.sheet_per_table:
                sn = sheet_name(stem, fig, taken, pset)
            else:
                # one sheet per panel: every table feeding the same panel(s)
                # lands on that panel's sheet.  A table shared across panels
                # keys on the whole set, so it appears once, on a tab whose
                # name says which panels it serves -- Fig2fgh, not a copy in
                # each of f, g and h.  Tables no panel reads share one
                # trailing sheet rather than a tab each.
                sn = SHEET_BAD.sub("-", f"{fig}{lab}" if lab
                                   else "additional")[:SHEET_MAX]
            # sort on the first panel, then single-panel sheets before the
            # ones shared across panels, so f comes before fgh comes before g
            key = (lab or "~", len(pset) or 9, sn)
            groups.setdefault(key, (sn, pset, []))[2].append(
                (f"{fig}{','.join(sorted(pset)) or ' (no panel)'}"
                 f"  {describe(stem, fig)}  [{f}]", t))
            note = "; ".join(x for x in (
                origin,
                "not tabular, kept as text" if kind == "text" else "",
                # worth saying out loud: it is why the sheet and the file
                # name disagree about which panel this is
                f"file name is stale: {disagree}" if disagree else "") if x)
            contents.append({"panel": pl,
                             "sheet": sn, "file": f, "rows": len(t),
                             "columns": t.shape[1],
                             "size_MB": round(size / 1e6, 2),
                             "note": note})

        # Contents in tab order, so the two read the same way; a table with
        # no panel sorts last, as its sheet does
        contents.sort(key=lambda c: (c["panel"] or "~", c["sheet"], c["file"]))

        if not groups and contents:
            # Still write the workbook: its Contents sheet is the only place a
            # reviewer looking for this figure's data learns where it went.
            xlsx = os.path.join(out if flat else d, f"SourceData_{fig}.xlsx")
            with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
                pd.DataFrame(contents)[["panel", "sheet", "file", "rows",
                                        "columns", "size_MB", "note"]] \
                    .to_excel(xw, sheet_name="Contents", index=False)
            written.append((xlsx, os.path.getsize(xlsx) / 1e6))
            print(f"{fig:<12}{0:>7}{omitted:>9}"
                  f"{os.path.getsize(xlsx) / 1e6:>8.2f}  "
                  f"{'(contents only)':<28}{os.path.basename(xlsx)}")
            rows += [dict(figure=fig, **c) for c in contents]
            continue
        if not groups:
            continue

        xlsx = os.path.join(out if flat else d, f"SourceData_{fig}.xlsx")
        n_sheets = 0
        with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
            pd.DataFrame(contents)[["panel", "sheet", "file", "rows",
                                    "columns", "size_MB", "note"]] \
                .to_excel(xw, sheet_name="Contents", index=False)
            # tab order follows the panels, so a reader moves left to
            # right through the figure; the no-panel sheet sorts last
            for key in sorted(groups):
                sn, _pset, blocks = groups[key]
                write_stacked(xw, sn, blocks)
                n_sheets += 1
        mb = os.path.getsize(xlsx) / 1e6
        written.append((xlsx, mb))
        panels = sorted(set().union(*(g[1] for g in groups.values()))
                        if groups else set())
        flag = "  <- OVER THE 30 MB LIMIT" if mb > NC_FILE_MB else ""
        shown = ",".join(panels) or "-"
        print(f"{fig:<12}{n_sheets:>7}{omitted:>9}{mb:>8.2f}  "
              f"panels {shown:<20} {os.path.basename(xlsx)}{flag}")
        rows += [dict(figure=fig, **c) for c in contents]

    cp = os.path.join(out if flat else src, "CONTENTS.tsv")
    pd.DataFrame(rows)[["figure", "panel", "sheet", "file", "rows", "columns",
                        "size_MB", "note"]].to_csv(cp, sep="\t", index=False)

    total = sum(mb for _, mb in written)
    n_om = sum(1 for r in rows if r["sheet"] == "(not included)")
    print("-" * 95)
    n_np = sum(1 for r in rows if not r.get("panel")
               and r["sheet"] != "(not included)")
    n_st = sum(1 for r in rows if "file name is stale" in str(r["note"]))
    print(f"{len(written)} workbook(s), {total:.1f} MB total, "
          f"{n_om} table(s) left out")
    if n_np:
        print(f"{n_np} sheet(s) carry no panel: neither the script nor the "
              f"file name says which panel reads them")
    if n_st:
        print(f"{n_st} sheet(s) are named for a panel the script disagrees "
              f"with; the script was used -- see the note column")
    print(f"wrote {'' if flat else 'one workbook per figure directory under '}"
          f"{out}/\n      {cp}")
    if total > NC_TOTAL_MB:
        print(f"\nWARNING: {total:.1f} MB exceeds the {NC_TOTAL_MB} MB "
              "combined limit; lower --max-mb")
    over = [os.path.basename(p) for p, mb in written if mb > NC_FILE_MB]
    if over:
        print(f"\nWARNING: over the {NC_FILE_MB} MB per-file limit: "
              f"{', '.join(over)}")
    if n_om and not a.doi:
        print("\nPass --doi once the Zenodo deposit has one, so the Contents "
              "sheets cite it instead of saying 'the Zenodo deposit'.")


if __name__ == "__main__":
    main()
