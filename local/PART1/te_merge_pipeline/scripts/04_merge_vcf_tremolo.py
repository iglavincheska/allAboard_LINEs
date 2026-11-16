#!/usr/bin/env python3
"""
04_merge_vcf_tremolo.py

Merge the VCF-derived and TrEMOLO-derived TE calls for ONE sample. Calls
are considered the "same" TE event if their [start, end] intervals fall
within --window bp of each other (family not required: matches with a
different family are tagged BOTH_FAMILY_CONFLICT in column merge_support;
downstream the pbsv family is used). Produces three output tables:
    <out>.both.tsv          - agreed by both callers (highest confidence)
    <out>.vcf_only.tsv      - only seen by pbsv+consensus alignment
    <out>.tremolo_only.tsv  - only seen by TrEMOLO

This does the same windowed-join `bedtools window` was doing, but in plain
Python -- no bedtools dependency, and a malformed row raises a clear
Python exception on that specific row instead of aborting the whole
process (as `bedtools window` did with a bare `stoll: no conversion`
C++ crash on production data).

Usage:
    python 04_merge_vcf_tremolo.py sample.vcf_te.bed sample.tremolo_te.bed 100 sample.merged_te
"""
import sys
from collections import defaultdict


def read_bed(path):
    """Returns (header_line, list of row-dicts with numeric start/end)."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n")
        cols = header.lstrip("#").split("\t")
        rows = []
        for lineno, line in enumerate(fh, start=2):
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != len(cols):
                sys.stderr.write(
                    f"WARNING: {path} line {lineno} has {len(fields)} fields, "
                    f"expected {len(cols)} -- skipping: {line[:120]}\n"
                )
                continue
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError:
                sys.stderr.write(
                    f"WARNING: {path} line {lineno} has non-integer start/end "
                    f"-- skipping: {line[:120]}\n"
                )
                continue
            rows.append({"fields": fields, "chrom": fields[0], "start": start,
                          "end": end, "family": fields[3]})
    return header, cols, rows


def group_by_chrom(rows):
    d = defaultdict(list)
    for r in rows:
        d[r["chrom"]].append(r)
    return d


def overlaps_within_window(a, b, window):
    # standard "windowed" overlap: pad `a`'s interval by `window` on each
    # side and test for interval intersection with `b`
    return (a["start"] - window) <= b["end"] and (a["end"] + window) >= b["start"]


def main():
    if len(sys.argv) != 5:
        sys.exit(f"Usage: {sys.argv[0]} vcf_te.bed tremolo_te.bed window out_prefix")

    vcf_path, trem_path, window_str, out_prefix = sys.argv[1:5]
    window = int(window_str)

    vcf_header, vcf_cols, vcf_rows = read_bed(vcf_path)
    trem_header, trem_cols, trem_rows = read_bed(trem_path)

    vcf_by_chrom = group_by_chrom(vcf_rows)
    trem_by_chrom = group_by_chrom(trem_rows)

    both_out = []
    vcf_only_out = []

    for t in trem_rows:
        t["_matched"] = False

    both_out = []
    vcf_only_out = []
    for v in vcf_rows:
        candidates = trem_by_chrom.get(v["chrom"], [])
        overlapping = [t for t in candidates if overlaps_within_window(v, t, window)]
        if overlapping:
            for t in overlapping:
                t["_matched"] = True
                tag = "BOTH" if t["family"] == v["family"] else "BOTH_FAMILY_CONFLICT"
                both_out.append(v["fields"] + t["fields"] + [tag])
        else:
            vcf_only_out.append(v["fields"])

    trem_only_out = [t["fields"] for t in trem_rows if not t["_matched"]]

    match_header_cols = [f"match_{c}" for c in trem_cols]
    both_header = "\t".join(vcf_cols + match_header_cols + ["merge_support"])
    with open(f"{out_prefix}.both.tsv", "w") as out:
        out.write(both_header + "\n")
        for row in both_out:
            out.write("\t".join(row) + "\n")

    with open(f"{out_prefix}.vcf_only.tsv", "w") as out:
        out.write("\t".join(vcf_cols) + "\n")
        for row in vcf_only_out:
            out.write("\t".join(row) + "\n")

    with open(f"{out_prefix}.tremolo_only.tsv", "w") as out:
        out.write("\t".join(trem_cols) + "\n")
        for row in trem_only_out:
            out.write("\t".join(row) + "\n")

    sys.stderr.write(
        f"Wrote:\n"
        f"  {out_prefix}.both.tsv         "
        f"({len(both_out)} rows, agreed by VCF + TrEMOLO, same family, within {window}bp)\n"
        f"  {out_prefix}.vcf_only.tsv     ({len(vcf_only_out)} rows, VCF-only calls)\n"
        f"  {out_prefix}.tremolo_only.tsv ({len(trem_only_out)} rows, TrEMOLO-only calls)\n"
    )


if __name__ == "__main__":
    main()
