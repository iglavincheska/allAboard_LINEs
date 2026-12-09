#!/usr/bin/env python3
"""
Build the two release trees into a fresh directory, leaving everything under
figures/ untouched as the backup.

    <out>/zenodo/scripts/            figure scripts, renamed references
    <out>/zenodo/source_data/<Fig>/  the data each figure actually reads
    <out>/zenodo/MANIFEST.tsv
    <out>/zenodo/NOTES.md            what was left alone, and why
    <out>/git/figures/               the same scripts, no data

Nothing is renamed or deleted in place: files are COPIED into the new tree
under their new names, and prune candidates are simply not copied.

    python3 /Users/iglavinchesk/allAboard_LINEs/figures/build_release.py
    python3 .../build_release.py --apply

Reuses the classifier in reorganise_source_data.py so the report and the
build can never disagree.
"""
import argparse
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reorganise_source_data as R   # noqa: E402

FIGDIR = R.FIGDIR

# Helper modules the figure scripts import, plus the standalone MFS1 panels.
HELPERS = ["style.py", "figure_helpers.py",
           "plot_blast_attribution.py", "panel_ec50.py", "assemble_pdf.py"]

# Never copy these into a release tree.
JUNK = re.compile(r"(^\.|\.bak$|\.pyc$|^__pycache__$|^Rplots\.pdf$|"
                  r"^\.DS_Store$)")

# Figures whose source data does NOT live in source_data*/<Fig>.  SuppFig12 is
# the R figure: it writes its tables into the R output directory, and the
# source_data/SuppFig12 folder holds pre-renumber orphans instead.  Candidates
# are tried in order; the one found is reported, never silently assumed.
SRC_OVERRIDE = {
    # SuppFig12.R writes here since it was given its own src_dir.  The old
    # SourceData_FigureSX folder is shared with Figure5_WWpopulation.R, so
    # copying it for SuppFig12 shipped Figure 5's panel a-d tables under the
    # wrong figure; it is deliberately not a fallback.
    "SuppFig12": ["output/SourceData_SuppFig12",
                  "output_renumbered/SourceData_SuppFig12"],
}


# Directories merged INTO a figure's source_data folder, on top of its own.
# Figure 5 is split across two: the six MFS1 inputs its Python script reads,
# and the a-d tables the R script writes.  Both have to sit in source_data/Fig5
# for either script to find them from the archive.
SRC_EXTRA = {
    "Fig5": ["output/SourceData_Fig5", "output_renumbered/SourceData_Fig5"],
}


# Provenance files no script opens but that belong in a deposit anyway.
KEEP_ALWAYS = re.compile(r"^(sessionInfo_|SourceData_)", re.I)


def load_used(path):
    """figure -> {files opened}, or None for a figure whose evidence is not
    usable (its run failed, or it was never traced).  Nothing is dropped for
    those: an unmeasured figure keeps everything."""
    if not path or not os.path.exists(path):
        return {}
    keep, bad = {}, set()
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(head)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(head):
                continue
            fig, name = f[ix["figure"]], f[ix["file"]]
            if f[ix["run"]] != "ok":
                bad.add(fig)
                continue
            keep.setdefault(fig, set())
            if f[ix["opened"]] in ("yes", "read", "probed"):
                keep[fig].add(name)      # a probe is evidence of need too
    for fig in bad:
        keep[fig] = None
    return keep


def resolve_extra(fig):
    """First existing extra source directory for this figure, or None."""
    for cand in SRC_EXTRA.get(fig, []):
        rp = os.path.realpath(os.path.join(FIGDIR, cand))
        if os.path.isdir(rp):
            return rp
    return None


def resolve_override(fig):
    """(path, [other candidates that also exist]) or (None, [])."""
    found = [c for c in SRC_OVERRIDE.get(fig, [])
             if os.path.isdir(os.path.realpath(os.path.join(FIGDIR, c)))]
    return (os.path.join(FIGDIR, found[0]), found[1:]) if found else (None, [])


def figure_scripts():
    """figure -> script path, plus every helper the figures need.

    Helpers are not just the top-level Python modules: WWpopulation/ holds
    WWpop_common.R, which SuppFig12.R sources.  Any .R in there that is not
    itself a figure script is a helper and must travel with it, or the R
    figure cannot run from the release tree.
    """
    figs = R.figures()
    extras = [os.path.join(FIGDIR, h) for h in HELPERS
              if os.path.exists(os.path.join(FIGDIR, h))]

    # A plot-only rewrite under WWpopulation/plot_only wins: it reads the
    # deposited source-data tables instead of the population call set, so it
    # is the version that can actually run from the archive.  Both land
    # flattened into WWpopulation/ so `source("wwpop_style.R")` resolves.
    po = os.path.join(FIGDIR, "WWpopulation", "plot_only")
    plot_only = {}
    if os.path.isdir(po):
        for name in sorted(os.listdir(po)):
            q = os.path.join(po, name)
            if not (name.endswith((".R", ".r")) and os.path.isfile(q)):
                continue
            if JUNK.search(name):
                continue
            m = re.fullmatch(r"((?:Supp)?Fig\d+)\.[Rr]", name)
            if m:
                figs[m.group(1)] = q            # replaces the full version
                plot_only[m.group(1)] = q
            else:
                extras.append(q)                # wwpop_style.R and friends

    # Compare by SERVED path, not by real path: once plot_only/SuppFig12.R
    # owns that figure, the full WWpopulation/SuppFig12.R is no longer a
    # figure script, but it still maps to the same served path -- and the
    # extras pass runs last, so it would overwrite the plot-only copy with
    # the version that cannot run from the archive.
    # Seed with the extras too: plot_only/Figure5_WWpopulation.R is a helper,
    # not a figure script, so the full version maps to the same served path and
    # -- being appended later -- would overwrite it.
    served = {_rel(v) for v in figs.values()} | {_rel(e) for e in extras}
    wp = os.path.join(FIGDIR, "WWpopulation")
    if os.path.isdir(wp):
        for name in sorted(os.listdir(wp)):
            p = os.path.join(wp, name)
            if (name.endswith((".R", ".r"))
                    and os.path.isfile(p)
                    and _rel(p) not in served
                    and not JUNK.search(name)):
                extras.append(p)
                served.add(_rel(p))

    # Drop an R helper that no shipped R script sources.  Once both R figures
    # are plot-only they source wwpop_style.R, leaving WWpop_common.R -- the
    # analysis half, full of ~/WP2 paths -- as dead weight.  Only source()
    # calls in R files count: Fig5.py names the file in a guard without
    # sourcing it, which is not a reason to ship 22 kB of analysis code.
    r_text = ""
    for q in list(figs.values()) + extras:
        if q.endswith((".R", ".r")):
            try:
                r_text += open(os.path.realpath(q), encoding="utf-8",
                               errors="replace").read()
            except OSError:
                pass
    sourced = set(re.findall(r'source\(\s*(?:file\.path\([^)]*?)?["\']([^"\']+\.[Rr])["\']',
                             r_text))
    sourced = {os.path.basename(x) for x in sourced}
    extras = [q for q in extras
              if not (q.endswith((".R", ".r")) and "plot_only" not in q
                      and os.path.basename(q) not in sourced)]
    return figs, extras, plot_only


def rewrite(text, pairs):
    for old, new in pairs:
        text = text.replace(f'"{old}"', f'"{new}"').replace(f"'{old}'", f"'{new}'")
    return text


# In the release tree the scripts sit in scripts/ and the data in
# source_data/, so FIGDIR/<root>/<FIG> no longer resolves.  Both roots become
# env-overridable and default one level up -- which is also what lets a
# reviewer (or verify_release.py) redirect outputs without editing anything.
SRC_RE = re.compile(
    r'^SRC = os\.path\.join\(FIGDIR, "(?:source_data|source_data_renumbered)", FIG\)$',
    re.M)
# Every script defaults WP2_ROOT to the author's home directory.  In a public
# archive that is both unusable and an overshare, so it is repointed at the
# archive root: the upstream fallbacks then resolve inside the tree and fail
# with a path the downloader can actually interpret.
WP2_RE = re.compile(r'^WP2 = os\.environ\.get\("WP2_ROOT", "[^"]*"\)$', re.M)
WP2_NEW = ('WP2 = os.environ.get("WP2_ROOT",\n'
           '                     os.path.dirname(os.path.dirname('
           'os.path.abspath(__file__))))')

OUT_RE = re.compile(
    r'^OUT = os\.path\.join\(FIGDIR, "(?:output|output_renumbered)"\)$', re.M)

SRC_NEW = ('SRC = os.path.join(os.environ.get("FIG_SRC_ROOT")\n'
           '                   or os.path.join(os.path.dirname(FIGDIR), "source_data"), FIG)')
OUT_NEW = ('OUT = (os.environ.get("FIG_OUT")\n'
           '       or os.path.join(os.path.dirname(FIGDIR), "output"))')


def _rel(path):
    """Served path for a script: plot_only/ is flattened into WWpopulation/."""
    rel = os.path.relpath(path, FIGDIR)
    return rel.replace(os.path.join("WWpopulation", "plot_only"), "WWpopulation")


# The R figures default their output and source directories to ~/WP2.  In the
# release tree they sit in scripts/WWpopulation/, so both become relative to
# the script, two levels up -- the same convention as the Python figures.
R_OUT_RE = re.compile(r'^out_dir <- Sys\.getenv\("WWPOP_OUT", [^\n]*\)$', re.M)
R_SRC_RE = re.compile(
    r'^SRC     <- Sys\.getenv\("WWPOP_SRC", file\.path\(out_dir, "([^"]+)"\)\)$', re.M)


def repath_r(text):
    """Returns the new text and how many defaults were rewritten."""
    n = 0
    text, k = R_OUT_RE.subn(
        'out_dir <- Sys.getenv("WWPOP_OUT",\n'
        '                      normalizePath(file.path(.here, "..", "..", "output"),\n'
        '                                    mustWork = FALSE))', text)
    n += k
    def _src(m):
        return ('SRC     <- Sys.getenv("WWPOP_SRC",\n'
                '                      normalizePath(file.path(.here, "..", "..",\n'
                f'                                    "source_data", "{m.group(1).replace("SourceData_", "")}"),\n'
                '                                    mustWork = FALSE))')
    text, k = R_SRC_RE.subn(_src, text)
    n += k
    return text, n


def repath(text, name):
    """Point a copied script at the release tree's layout.

    Returns the new text plus how many of the two assignments were found, so
    a script whose paths are spelled differently gets reported instead of
    being shipped with paths that cannot resolve.
    """
    text, n_src = SRC_RE.subn(SRC_NEW, text)
    text, n_out = OUT_RE.subn(OUT_NEW, text)
    text = WP2_RE.sub(WP2_NEW, text)

    # Fig5 looks for the R script beside itself or under mfs1/; in the
    # release tree it lives in WWpopulation/.  Added on one line so the
    # surrounding call keeps working whatever its indentation.
    if name == "Fig5.py":
        text = text.replace(
            'os.path.join(FIGDIR, "mfs1", name)',
            'os.path.join(FIGDIR, "WWpopulation", name), '
            'os.path.join(FIGDIR, "mfs1", name)')
    return text, n_src, n_out

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--used", nargs="?", const="", default=None,
                    help="keep only the tables a figure actually opened, as "
                         "recorded by trace_used_source_data.py; defaults to "
                         "<release>/_trace/USED.tsv when given with no value. "
                         "Figures whose run failed, or that were never traced, "
                         "keep everything.")
    ap.add_argument("--keep-whole", default="",
                    help="comma-separated figures to exempt from --used, kept "
                         "with every table. Use it for any figure that comes "
                         "out DIFFER after a prune: the read trace missed "
                         "something, and the pixel comparison is the oracle.")
    ap.add_argument("--out", default=os.path.join(
        os.path.dirname(FIGDIR), "_release_final"),
        help="where to build (must not already hold a build unless --force)")
    ap.add_argument("--apply", action="store_true", help="actually copy")
    ap.add_argument("--force", action="store_true",
                    help="overwrite an existing build directory")
    args = ap.parse_args()

    figs, extras, plot_only = figure_scripts()
    if not figs:
        sys.exit(f"no figure scripts found in {FIGDIR}")

    decl, ment, frag, root = {}, {}, {}, {}
    for fig, path in figs.items():
        d, m, g = R.script_files(path)
        decl[fig], ment[fig], frag[fig], root[fig] = d, m, g, R.src_root(path)

    renames, prunes, reviews, dynamic, _ = R.classify(
        figs, decl, ment, frag, root)

    # rename plan per figure, and the set of files to skip
    ren_by_fig = {}
    for fig, d, old, new, kind, size in renames:
        ren_by_fig.setdefault(fig, []).append((old, new, kind))
    skip = {(fig, f) for fig, f, _s, _w, _r in prunes}

    out = os.path.abspath(args.out)
    zs = os.path.join(out, "zenodo", "scripts")
    zd = os.path.join(out, "zenodo", "source_data")
    gs = os.path.join(out, "git", "figures")

    if os.path.exists(out) and os.listdir(out) and not args.force:
        sys.exit(f"{out} already exists and is not empty -- use --force "
                 "or pick another --out")

    used_path = args.used
    if used_path == "":
        used_path = os.path.join(os.path.dirname(FIGDIR), "_release_final",
                                 "_trace", "USED.tsv")
        if not os.path.exists(used_path):
            used_path = os.path.join(out, "_trace", "USED.tsv")
    used = load_used(used_path)
    for w in (x.strip() for x in args.keep_whole.split(",")):
        if w:
            used[w] = None            # None = keep everything for this figure
    if used:
        n_keep = sum(1 for v in used.values() if v is not None)
        print(f"  using read evidence from {used_path}")
        whole = sorted(k for k, v in used.items() if v is None)
        print(f"  {n_keep} figure(s) filtered to the tables they opened; "
              f"{len(whole)} kept whole"
              + (f" ({', '.join(whole)})" if whole else "") + "\n")

    manifest, notes, planned_files = [], [], 0
    unrenamed, dropped = [], 0

    print(f"building into {out}")
    print(f"  originals under {FIGDIR} are not touched\n")

    for fig in sorted(figs, key=lambda k: (len(k), k)):
        over, alts = resolve_override(fig)
        if over:
            d = os.path.realpath(over)
            notes.append(f"- **{fig}** source data taken from `"
                         f"{os.path.relpath(d, FIGDIR)}`, not "
                         f"`{root[fig]}/{fig}` (which holds pre-renumber "
                         f"orphans).")
            if alts:
                notes.append(f"  - AMBIGUOUS: these also exist and were NOT "
                             f"used: {', '.join(alts)}. Decide which naming "
                             f"is correct before depositing.")
        else:
            d = os.path.realpath(os.path.join(FIGDIR, root[fig], fig))

        if not os.path.isdir(d):
            print(f"  {fig:<11} no source directory")
            continue

        rmap = {o: n for o, n, k in ren_by_fig.get(fig, [])}
        kept = 0
        for f in sorted(os.listdir(d)):
            sp = os.path.join(d, f)
            if JUNK.search(f) or not os.path.isfile(sp):
                continue
            if (fig, f) in skip:
                continue
            target = rmap.get(f, f)
            # The trace ran against a built tree, so USED.tsv holds the names
            # files carry AFTER renaming.  Match on the target name, and on
            # the source name too, so the evidence works whichever tree it
            # was collected from.
            keep_set = used.get(fig)
            if (keep_set is not None and not KEEP_ALWAYS.match(f)
                    and target not in keep_set and f not in keep_set):
                dropped += 1
                continue
            if target == f and R.new_name(fig, f) != f and not over:
                unrenamed.append((fig, f, R.new_name(fig, f)))
            manifest.append((fig, f, target,
                             os.path.getsize(sp),
                             os.path.relpath(d, FIGDIR)))
            kept += 1
            if args.apply:
                os.makedirs(os.path.join(zd, fig), exist_ok=True)
                shutil.copy2(sp, os.path.join(zd, fig, target))
        # merge any extra source directory (already correctly prefixed, so
        # nothing to rename) into the same folder
        xd = resolve_extra(fig)
        if xd:
            n_x = 0
            for f in sorted(os.listdir(xd)):
                sp = os.path.join(xd, f)
                if JUNK.search(f) or not os.path.isfile(sp):
                    continue
                manifest.append((fig, f, f, os.path.getsize(sp),
                                 os.path.relpath(xd, FIGDIR)))
                n_x += 1
                if args.apply:
                    os.makedirs(os.path.join(zd, fig), exist_ok=True)
                    shutil.copy2(sp, os.path.join(zd, fig, f))
            if n_x:
                kept += n_x
                notes.append(f"- **{fig}** also collects {n_x} table(s) from "
                             f"`{os.path.relpath(xd, FIGDIR)}` (the R panels), "
                             f"merged into `source_data/{fig}`.")

        planned_files += kept
        nr = len(rmap)
        print(f"  {fig:<11} {kept:>4} file(s)"
              + (f", {nr} renamed" if nr else "")
              + (f"   [from {os.path.relpath(d, FIGDIR)}]" if over else ""))

    # ---- scripts -------------------------------------------------------- #
    script_rows, repath_warn = [], []
    for fig, path in sorted(figs.items()):
        pairs = [(o, n) for o, n, k in ren_by_fig.get(fig, []) if k == "owned"]
        rel = _rel(path)
        txt = open(os.path.realpath(path), encoding="utf-8").read()
        if path.endswith(".py"):
            new_txt = rewrite(txt, pairs)
            new_txt, n_src, n_out = repath(new_txt, os.path.basename(path))
            if not n_src or not n_out:
                repath_warn.append((rel, n_src, n_out))
        elif fig in plot_only:
            new_txt, n_r = repath_r(txt)
            if n_r != 2:
                repath_warn.append((rel, n_r, "R: expected 2 defaults"))
        else:
            new_txt = txt
        script_rows.append((rel, len(pairs), txt != new_txt))
        if args.apply:
            for base in (zs, gs):
                dst = os.path.join(base, rel)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                with open(dst, "w", encoding="utf-8") as fh:
                    fh.write(new_txt)
                shutil.copystat(os.path.realpath(path), dst)

    for p in extras:
        rel = _rel(p)
        # A plot-only helper is a figure script in all but name (Figure5_
        # WWpopulation.R does not match Fig<n>.R), so its paths need the same
        # rewrite or they ship pointing at the author's home directory.
        if "plot_only" in p and p.endswith((".R", ".r")):
            txt = open(os.path.realpath(p), encoding="utf-8").read()
            new_txt, n_r = repath_r(txt)
            script_rows.append((rel, 0, txt != new_txt))
            if args.apply:
                for base in (zs, gs):
                    dst = os.path.join(base, rel)
                    os.makedirs(os.path.dirname(dst), exist_ok=True)
                    with open(dst, "w", encoding="utf-8") as fh:
                        fh.write(new_txt)
            continue
        script_rows.append((rel, 0, False))
        if args.apply:
            for base in (zs, gs):
                dst = os.path.join(base, rel)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(os.path.realpath(p), dst)

    for rel, n_src, n_out in repath_warn:
        print(f"  WARNING {rel}: SRC found {n_src}x, OUT found {n_out}x -- "
              "its paths are spelled differently and will not resolve in the "
              "release tree")
    print(f"\n  scripts     {len(script_rows)} file(s), "
          f"{sum(1 for r in script_rows if r[2])} with rewritten references")
    print(f"  data        {planned_files} file(s) kept, "
          f"{len(prunes)} prune candidate(s) not copied"
          + (f", {dropped} not opened by any figure" if dropped else ""))
    print(f"  left as-is  {len(unrenamed)} file(s) a rename could not be "
          "proved safe for")

    if not args.apply:
        print("\nDry run -- nothing written. Rerun with --apply.")
        return

    # ---- manifest + notes ----------------------------------------------- #
    os.makedirs(os.path.join(out, "zenodo"), exist_ok=True)
    mp = os.path.join(out, "zenodo", "MANIFEST.tsv")
    with open(mp, "w") as fh:
        fh.write("figure\toriginal_name\tarchived_name\tbytes\tfrom\n")
        for row in manifest:
            fh.write("\t".join(str(x) for x in row) + "\n")

    np_ = os.path.join(out, "zenodo", "NOTES.md")
    with open(np_, "w") as fh:
        fh.write("# How this tree was built\n\n")
        fh.write(f"Copied from `{FIGDIR}`, which is unchanged.\n\n")
        fh.write("Data files are named for the figure whose directory they "
                 "sit in. Files whose name is assembled at run time, or that "
                 "a borrowed panel function reads through another figure's "
                 "`FILES` dict, keep their original name: renaming those "
                 "needs a code change rather than a string replace, so they "
                 "were left alone.\n\n")
        if dropped:
            fh.write(f"Tables no figure opens are not included: {dropped} "
                     "file(s) were left out on the evidence of a traced run "
                     "of every script. Intermediate and diagnostic tables "
                     "live in the full analysis deposit instead.\n\n")
        fh.write("## Running a figure\n\n"
                 "Every path is resolved relative to the script's own "
                 "location, so the archive can be unpacked anywhere and run "
                 "from any working directory:\n\n"
                 "```\n"
                 "cd zenodo/scripts\n"
                 "python3 Fig1.py                 # -> ../output/\n"
                 "cd WWpopulation && Rscript SuppFig12.R\n"
                 "```\n\n"
                 "Two optional variables override the defaults: `FIG_SRC_ROOT` "
                 "(default `../source_data`) and `FIG_OUT` (default "
                 "`../output`). The R figures use `WWPOP_SRC` and "
                 "`WWPOP_OUT`.\n\n"
                 "No script needs anything outside this archive. A path under "
                 "the archive root appearing in a \"file not found\" message "
                 "means that input was not deposited, not that it is missing "
                 "from your machine.\n\n")
        if notes:
            fh.write("## Source directories\n\n" + "\n".join(notes) + "\n\n")
        if unrenamed:
            fh.write("## Left under their original name\n\n")
            fh.write("| figure | file | name it would have taken |\n")
            fh.write("|---|---|---|\n")
            for fig, f, would in sorted(unrenamed):
                fh.write(f"| {fig} | `{f}` | `{would}` |\n")
            fh.write("\n")
        if prunes:
            fh.write("## Not copied\n\n")
            fh.write("| figure | file | bytes | reason |\n|---|---|---|---|\n")
            for fig, f, size, who, why in sorted(prunes, key=lambda r: -r[2]):
                fh.write(f"| {fig} | `{f}` | {size} | {why} |\n")

    print(f"\nwrote {mp}\n      {np_}")
    print(f"\nzenodo tree: {os.path.join(out, 'zenodo')}")
    print(f"git tree:    {os.path.join(out, 'git')}")
    print("\nNext: run the figures against the zenodo tree to confirm it is "
          "self-contained, e.g.\n"
          f"  cd {zs} && python3 Fig1.py")


if __name__ == "__main__":
    main()
