#!/usr/bin/env python3
"""
snp_bam_filter.py - SNP-calling BAM: keep only reads that align end to end in one place, with few differences.
Removed (first matching reason counted): secondary / supplementary / duplicate / QC-fail / unmapped; MAPQ < --min-mapq;
split reads (SA tag); soft + hard clipping > --max-clip bp in total; NM / aligned reference length > --max-div.
Reads around structural variants (new TE insertions, duplication or deletion borders) are clipped or split and are
therefore removed too; misplaced reads from copies absent from the reference are removed if they are split, clipped
or diverged.
Usage: snp_bam_filter.py in.bam out.bam stats.tsv [--min-mapq 20 --max-clip 50 --max-div 0.01]
"""
import argparse, collections
import pysam

ap = argparse.ArgumentParser()
ap.add_argument("inp"); ap.add_argument("out"); ap.add_argument("stats")
ap.add_argument("--min-mapq", type=int, default=20); ap.add_argument("--max-clip", type=int, default=50)
ap.add_argument("--max-div", type=float, default=0.01)
a = ap.parse_args()
n = collections.Counter()
with pysam.AlignmentFile(a.inp) as fi, pysam.AlignmentFile(a.out, "wb", template=fi) as fo:
    for r in fi.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            n["not_primary_or_unmapped"] += 1; continue
        n["primary_mapped"] += 1
        if r.mapping_quality < a.min_mapq:
            n["low_mapq"] += 1; continue
        if r.has_tag("SA"):
            n["split"] += 1; continue
        clip = sum(l for op, l in r.cigartuples if op in (4, 5))
        if clip > a.max_clip:
            n["clipped"] += 1; continue
        alen = r.reference_length or 1
        if r.has_tag("NM") and r.get_tag("NM") / alen > a.max_div:
            n["diverged"] += 1; continue
        n["kept"] += 1
        fo.write(r)
pysam.index(a.out)
with open(a.stats, "w") as fh:
    fh.write("category\treads\tpct_of_primary_mapped\n")
    for k in ("primary_mapped", "low_mapq", "split", "clipped", "diverged", "kept", "not_primary_or_unmapped"):
        fh.write(f"{k}\t{n[k]}\t{100 * n[k] / max(n['primary_mapped'], 1):.2f}\n")
print(open(a.stats).read())
