#!/usr/bin/env python3
"""Figure 5 — LINEs in the worldwide Z. tritici population and functional consequences

Builds the complete Figure 5 from two parts:
  Top part (a-d): worldwide population panels from R script
    a  singleton fraction vs insertion loci per family
    b  median copies per strain per cluster
    c  candidate genes near non-reference active-LINE insertions (if functional annotation available)
    d  insertion maps at candidate loci

  Bottom part (e-g): MFS1 screen results from Python scripts
    e  MFS1 insert map (matplotlib)
    f  MFS1 BLAST scatter plot (matplotlib)
    g  terbinafine EC50 (matplotlib)
    L  shared legend for e and f

Workflow:
  1. Figure5_WWpopulation.R generates panels a-d (PDF)
  2. plot_blast_attribution.py generates panels e, f, L (PDF)
  3. panel_ec50.py generates panel g (PDF)
  4. assemble_pdf.py composes them into final Fig5.pdf

Usage:
  python Fig5.py
  python Fig5.py --panel abcd     # Top part only
  python Fig5.py --panel efg      # Bottom part only
  python Fig5.py --source-only    # Copy source data only, don't build figures
"""
import os
import sys
import shutil
import argparse
import subprocess
from pathlib import Path

FIG = "Fig5"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGDIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(FIGDIR, "output")
SRC = os.path.join(FIGDIR, "source_data", FIG)

POPULATION_DIR = os.environ.get(
    "POPULATION_DIR", os.path.join(WP2, "data", "07_population", "FINAL"))


def _first_existing(*paths):
    """First path that exists, else the first candidate (so the error message
    names a sensible location rather than whichever was tried last)."""
    for q in paths:
        if q and os.path.exists(q):
            return q
    return paths[0]


# The phenotype table sits in ~/packages/dfam, not under WP2; keep the old
# location as a fallback so either layout works.
PHENOTYPES = os.environ.get("PHENOTYPES") or _first_existing(
    os.path.join(os.path.expanduser("~"), "packages", "dfam", "phenotypes_mfs1.txt"),
    os.path.join(WP2, "packages", "dfam", "phenotypes_mfs1.txt"),
    os.path.join(FIGDIR, "source_data", FIG, "phenotypes_mfs1.txt"))


def script_path(name):
    """Locate a helper script: prefer a copy inside figures/, so the repo can
    build Figure 5 from a clone, and fall back to POPULATION_DIR."""
    return _first_existing(os.path.join(FIGDIR, name),
                           os.path.join(FIGDIR, "mfs1", name),
                           os.path.join(POPULATION_DIR, name))

OUT_MFS1 = os.path.join(LOCAL_OUT, "LINEs", "MFS1_screen")
OUT_POPULATION = os.path.join(LOCAL_OUT, "GENE")

# The inputs the MFS1 panels read. Declared as a literal dict, like the other
# figure scripts, so the release check can see what this figure needs; copied
# into source_data/Fig5 by build_source() so the figure rebuilds from the
# archive rather than only from a full LOCAL_OUT tree.
FILES = {"blast":  "mfs1_w2020_vs_ZymTri_2023.full.tsv",
         "anchor": "amplicons_vs_mfs1ref.tsv",
         "ref":    "mfs1_atg_plus2000.fasta",
         "rows":   "map_rows.tsv",
         "types":  "all_types.tsv",
         "pheno":  "phenotypes_mfs1.txt"}


# Tables the MFS1 panels write with --source-data.  Named here, all four,
# so the release check can see them: panel_ec50.py derives the _stats name
# from the one it is given, and a filename no script mentions is treated as
# unreferenced and left out of the archive.
SRC_TABLES = ("Fig5e_insert_map.tsv", "Fig5f_blast_hits.tsv",
              "Fig5g_ec50.tsv", "Fig5g_ec50_stats.tsv")


def _upstream(k):
    return PHENOTYPES if k == "pheno" else os.path.join(OUT_MFS1, FILES[k])


def src(k):
    return os.path.join(SRC, FILES[k])


def inp(k):
    """The archived copy when present, otherwise the upstream original."""
    return src(k) if os.path.exists(src(k)) else _upstream(k)

PANELS_DIR = os.path.join(OUT, "panels")
COMBINED_FIG = os.path.join(OUT, "Fig5.pdf")


def run_cmd(cmd, description):
    """Run a shell command and report progress."""
    print(f"\n{description}...")
    print(f"  {' '.join(cmd) if isinstance(cmd, list) else cmd}")
    if isinstance(cmd, str):
        result = subprocess.run(cmd, shell=True)
    else:
        result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"ERROR: {description} failed with code {result.returncode}")
        sys.exit(1)


def build_top_panels():
    """Panels a-d from Figure5_WWpopulation.R.

    In the workflow these are built by rule fig5_panels_abcd, which runs the
    R script in its own conda environment (envs/r_wwpop.yaml); this function
    then only has to find the PDF.  Running R from here used to invoke a bare
    "Rscript" from inside the python environment, which has no R, so it
    worked only where a system R happened to be on PATH.

    The direct call is kept as a fallback so the figure can still be built
    standalone.  Delete output/Figure5_top_abcd.pdf to force a rebuild.
    """
    top_pdf = os.path.join(OUT, "Figure5_top_abcd.pdf")
    if os.path.exists(top_pdf):
        print(f"\n--- Top panels (a-d) ---")
        print(f"  using the panels already built: {top_pdf}")
        return

    r_script = script_path("Figure5_WWpopulation.R")
    if not os.path.exists(r_script):
        print(f"ERROR: R script not found: {r_script}")
        sys.exit(1)

    env = os.environ.copy()
    env["WWPOP_SIZE"] = "210x198"
    env["WWPOP_NAME"] = "Figure5_top_abcd"
    # The R script chooses its output directory from WWPOP_OUT, not from the
    # working directory; it must itself run beside the helper it sources by
    # bare name. Running it with cwd=OUT breaks that source().  Which helper
    # depends on the version: the analysis script sources WWpop_common.R, the
    # plot-only one sources wwpop_style.R.
    env["WWPOP_OUT"] = OUT
    r_dir = os.path.dirname(os.path.abspath(r_script))
    helpers = [h for h in ("wwpop_style.R", "WWpop_common.R")
               if os.path.exists(os.path.join(r_dir, h))]
    if not helpers:
        print(f"ERROR: neither wwpop_style.R nor WWpop_common.R found next to "
              f"{r_script}")
        print("       (in the repo it may be a symlink; check it still resolves)")
        sys.exit(1)

    cmd = ["Rscript", os.path.basename(r_script)]
    print(f"\n--- Generating top panels (a-d) ---")
    print(f"  R script: {r_script}")
    print(f"  Run from: {r_dir}")
    print(f"  Output dir: {OUT}")
    os.makedirs(OUT, exist_ok=True)
    result = subprocess.run(cmd, cwd=r_dir, env=env)
    if result.returncode != 0:
        print(f"ERROR: R script failed with code {result.returncode}")
        sys.exit(1)

    top_pdf = os.path.join(OUT, "Figure5_top_abcd.pdf")
    if os.path.exists(top_pdf):
        print(f"✓ Generated: {top_pdf}")
    else:
        print(f"WARNING: Expected output not found: {top_pdf}")


def build_bottom_panels():
    """Generate panels e, f, g, L from Python scripts"""
    os.makedirs(PANELS_DIR, exist_ok=True)

    if not os.path.exists(inp("pheno")):
        print(f"ERROR: Phenotype file not found: {inp('pheno')}")
        sys.exit(1)

    # Panel e: MFS1 insert map
    print(f"\n--- Generating panel e (MFS1 insert map) ---")
    cmd = [
        "python3", script_path("plot_blast_attribution.py"),
        "--blast", inp("blast"),
        "--anchor-blast", inp("anchor"),
        "--anchor-ref-pos", "2001",
        "--ref-fasta", inp("ref"),
        "--rows", inp("rows"),
        "--mode", "map", "--dedup", "none", "--evalue-cut", "1e-5",
        "--shade-identity", "--gene-length", "450", "--show-strand",
        "--align-guides", "--gene-center", "--no-gene-axis",
        "--legend-pos", "none", "--style", "nature", "--font", "Helvetica",
        "--source-data", os.path.join(SRC, SRC_TABLES[0]),
        "--figsize", "2.99x3.20", "--out", os.path.join(PANELS_DIR, "Figure5_panel_e.pdf")
    ]
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"ERROR: plot_blast_attribution.py --mode map failed")
        sys.exit(1)

    # Panel f: BLAST scatter
    print(f"\n--- Generating panel f (BLAST scatter) ---")
    cmd = [
        "python3", script_path("plot_blast_attribution.py"),
        "--blast", inp("blast"),
        "--mode", "scatter", "--per-category", "--collapse", "profile",
        "--size-by-count", "--rank", "bitscore", "--evalue-cut", "1e-5",
        "--open-marker", "X", "--medians",
        "--annotate", inp("types"),
        "--legend-pos", "none", "--style", "nature", "--font", "Helvetica",
        "--source-data", os.path.join(SRC, SRC_TABLES[1]),
        "--figsize", "3.06x3.05", "--out", os.path.join(PANELS_DIR, "Figure5_panel_f.pdf")
    ]
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"ERROR: plot_blast_attribution.py --mode scatter failed")
        sys.exit(1)

    # Panel g: EC50
    print(f"\n--- Generating panel g (terbinafine EC50) ---")
    cmd = [
        "python3", script_path("panel_ec50.py"),
        "--phenotypes", inp("pheno"),
        "--legend-pos", "in", "--ymax", "0.4",
        "--style", "nature", "--font", "Helvetica",
        "--source-data", os.path.join(SRC, SRC_TABLES[2]),
        "--figsize", "1.91x3.58", "--out", os.path.join(PANELS_DIR, "Figure5_panel_g.pdf")
    ]
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"ERROR: panel_ec50.py failed")
        sys.exit(1)

    # Shared legend for e and f
    print(f"\n--- Generating shared legend (panel L) ---")
    cmd = [
        "python3", script_path("plot_blast_attribution.py"),
        "--mode", "legend", "--evalue-cut", "1e-5",
        "--open-marker", "X", "--show-strand", "--legend-ncol", "3",
        "--style", "nature", "--font", "Helvetica",
        "--figsize", "7.61x0.15", "--out", os.path.join(PANELS_DIR, "Figure5_panel_L.pdf")
    ]
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"ERROR: plot_blast_attribution.py --mode legend failed")
        sys.exit(1)


def assemble_bottom_part():
    """Compose bottom panels (e, f, g, L) into one PDF"""
    print(f"\n--- Assembling bottom part (e, f, g, L) ---")
    bottom_pdf = os.path.join(OUT, "Figure5_bottom_efg.pdf")
    cmd = [
        "python3", script_path("assemble_pdf.py"),
        "--pdf-dir", PANELS_DIR,
        "--rows", "e,f,g|L",
        "--width", "210", "--gap", "3", "--row-gap", "3",
        "--align", "centre", "--letters", "e,f,g,",
        "--out", bottom_pdf
    ]
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(f"ERROR: assemble_pdf.py failed")
        sys.exit(1)

    if os.path.exists(bottom_pdf):
        print(f"✓ Generated: {bottom_pdf}")
    else:
        print(f"ERROR: Assembled bottom PDF not found: {bottom_pdf}")
        sys.exit(1)


def assemble_complete_figure():
    """Merge top and bottom parts into final Fig5.pdf"""
    print(f"\n--- Assembling complete Figure 5 ---")
    try:
        from pypdf import PdfReader, PdfWriter
    except ImportError:
        print("ERROR: pypdf not installed. Install with: pip install pypdf")
        sys.exit(1)

    top_pdf = os.path.join(OUT, "Figure5_top_abcd.pdf")
    bottom_pdf = os.path.join(OUT, "Figure5_bottom_efg.pdf")

    if not os.path.exists(top_pdf):
        print(f"ERROR: Top PDF not found: {top_pdf}")
        sys.exit(1)
    if not os.path.exists(bottom_pdf):
        print(f"ERROR: Bottom PDF not found: {bottom_pdf}")
        sys.exit(1)

    writer = PdfWriter()

    # Read and add top part
    with open(top_pdf, "rb") as f:
        reader = PdfReader(f)
        for page in reader.pages:
            writer.add_page(page)

    # Read and add bottom part
    with open(bottom_pdf, "rb") as f:
        reader = PdfReader(f)
        for page in reader.pages:
            writer.add_page(page)

    os.makedirs(os.path.dirname(COMBINED_FIG), exist_ok=True)
    with open(COMBINED_FIG, "wb") as f:
        writer.write(f)

    print(f"✓ Generated: {COMBINED_FIG}")


def build_source():
    """Copy this figure's inputs into source_data/Fig5 so the figure can be
    rebuilt from the released archive alone."""
    os.makedirs(SRC, exist_ok=True)
    print(f"\n--- Collecting source data -> {SRC} ---")
    n_ok = n_miss = 0
    for k in FILES:
        up, dst = _upstream(k), src(k)
        if not os.path.exists(up):
            print(f"  missing upstream, not copied: {up}")
            n_miss += 1
            continue
        if (not os.path.exists(dst)
                or os.path.getmtime(up) > os.path.getmtime(dst)):
            shutil.copy2(up, dst)
            print(f"  copied  {FILES[k]}")
        else:
            print(f"  current {FILES[k]}")
        n_ok += 1
    print(f"  {n_ok}/{len(FILES)} input(s) in {SRC}"
          + (f", {n_miss} missing" if n_miss else ""))


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--panel", default="abcdefg",
                   choices=["abcd", "efg", "abcdefg"],
                   help="Which panels to build (default: all)")
    p.add_argument("--source-only", action="store_true",
                   help="Only copy/prepare source data, don't build figures")
    args = p.parse_args()

    os.makedirs(OUT, exist_ok=True)

    # Always stage this figure's inputs into source_data/Fig5 so the release
    # bundler finds them; --source-only stops after staging.
    build_source()
    if args.source_only:
        return

    if args.panel in ("abcd", "abcdefg"):
        build_top_panels()

    if args.panel in ("efg", "abcdefg"):
        os.makedirs(SRC, exist_ok=True)       # the panels write their tables here
        build_bottom_panels()
        assemble_bottom_part()

    if args.panel == "abcdefg":
        assemble_complete_figure()
        print(f"\n{'='*70}")
        print(f"Figure 5 complete!")
        print(f"Output: {COMBINED_FIG}")
        print(f"{'='*70}")


if __name__ == "__main__":
    main()
