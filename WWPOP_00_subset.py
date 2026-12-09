#!/usr/bin/env python3
"""Derive the worldwide-population call subset the figure scripts actually read.

allIsolatesAssigned.tsv is 1.25 GB and 25 columns.  WWpop_common.R uses eight
of those columns and, one line after reading the file, filters it to the
isolates listed in Metadata_WWpopulation.txt.  Everything else is loaded and
discarded -- through base read.table(), which needs well over 10 GB of RAM to
do it.  This script performs that reduction up front, so the archive carries
a 56 MB gzipped input and Supplementary Figure 12 is reproducible on an
ordinary machine.

The original table is CC BY 4.0, which permits adaptation provided the
changes are indicated: this script IS that indication, and
input_data/WWpopulation/README.txt carries the attribution and the DOI of the
full table.

It streams, so peak memory is the isolate set (a few thousand strings) and
one line, not the table.  It is not a workflow rule: its input is the full
table, which lives outside the archive, so it runs at archive-assembly time
(build_full_pipeline.sh) and ships as the record of how the subset was made.

Usage:
  python3 WWPOP_00_subset.py \
      --calls    /path/to/allIsolatesAssigned.tsv \
      --metadata /path/to/Metadata_WWpopulation.txt \
      --out      /path/to/allIsolatesAssigned.subset.tsv.gz
"""
import argparse
import csv
import gzip
import os
import sys

# The eight columns WWpop_common.R reads.  Checked against every use of
# `allinfo` in WWpop_common.R, SuppFig12.R and Figure5_WWpopulation.R: each
# one either filters the frame or derives a summary, and none writes it out,
# so no deposited source-data table loses a column.
KEEP = ("iso_id", "te_id", "te_group", "same_insertion",
        "Assigned_Cluster_String", "ctg", "start", "end")
ISOLATE_COLUMN = "isolate_id"      # metadata's name; renamed to iso_id in R


def open_text(path):
    """Plain or gzipped, decided by the name."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, "r", newline="")


def isolates(path):
    with open_text(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise SystemExit(f"ERROR: {path} is empty")
        if ISOLATE_COLUMN not in header:
            raise SystemExit(
                f"ERROR: {os.path.basename(path)} has no {ISOLATE_COLUMN!r} column\n"
                f"  columns: {', '.join(header[:10])}")
        i = header.index(ISOLATE_COLUMN)
        found = {row[i] for row in reader if len(row) > i and row[i]}
    if not found:
        raise SystemExit(f"ERROR: no isolates in {path}")
    return found


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", required=True, help="the full allIsolatesAssigned.tsv")
    ap.add_argument("--metadata", required=True, help="Metadata_WWpopulation.txt")
    ap.add_argument("--out", required=True, help="gzipped subset to write")
    ap.add_argument("--keep-all-isolates", action="store_true",
                    help="subset the columns but keep every row")
    a = ap.parse_args()

    keep_iso = None if a.keep_all_isolates else isolates(a.metadata)
    if keep_iso is not None:
        print(f"  {len(keep_iso)} isolate(s) in {os.path.basename(a.metadata)}")

    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    seen, kept, dropped = set(), 0, 0

    with open_text(a.calls) as fh, gzip.open(a.out, "wt", newline="",
                                             compresslevel=9) as out:
        reader = csv.reader(fh, delimiter="\t")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        try:
            header = next(reader)
        except StopIteration:
            raise SystemExit(f"ERROR: {a.calls} is empty")
        missing = [c for c in KEEP if c not in header]
        if missing:
            raise SystemExit(
                f"ERROR: {os.path.basename(a.calls)} lacks column(s): "
                f"{', '.join(missing)}\n  columns found: {', '.join(header)}")
        idx = [header.index(c) for c in KEEP]
        iso_at = header.index("iso_id")
        print(f"  {len(header)} column(s) in, {len(KEEP)} out: {', '.join(KEEP)}")
        writer.writerow(KEEP)
        for row in reader:
            if len(row) <= iso_at:
                continue
            if keep_iso is not None and row[iso_at] not in keep_iso:
                dropped += 1
                continue
            seen.add(row[iso_at])
            writer.writerow([row[i] if i < len(row) else "" for i in idx])
            kept += 1

    size = os.path.getsize(a.out) / 1e6
    print(f"  {kept} row(s) kept, {dropped} dropped, {len(seen)} isolate(s) present")
    print(f"  -> {a.out}  ({size:.0f} MB gzipped)")
    if keep_iso is not None:
        absent = keep_iso - seen
        if absent:
            print(f"  NOTE: {len(absent)} metadata isolate(s) have no calls, e.g. "
                  f"{', '.join(sorted(absent)[:4])}")
    if not kept:
        raise SystemExit("ERROR: nothing was kept -- do the isolate names match?")


if __name__ == "__main__":
    sys.exit(main())
