#!/usr/bin/env python3
"""
read_check.py - read-level test of candidate SNP sites (one sample): do the reads carrying the alternative allele look
like reads that belong here, or like reads from another copy (new TE copy / duplication / paralog absent from the
reference) placed here by the aligner?

For every site, the reads of the sample covering it (MAPQ >= --min-mapq, not secondary/QC-fail/duplicate; supplementary
pieces included, as in bcftools mpileup) are split into alt reads and ref reads (base quality >= --min-baseq), and for
each read:
  (1) split   the read has a supplementary/primary partner (SA tag): pbmm2 placed parts of it in different places
      clip    the read is soft/hard-clipped (>= --min-clip bp) at an alignment end within --clip-dist bp of the site
  (2) local mismatch density in +- --window bp around the site (substitutions per kb of aligned window), counted
        mm_all     excluding the site itself
        mm_nocand  also excluding all candidate sites of the sample (--candidates; default: the sites themselves),
                   so that real clusters of mutations carried by one lineage (Dim2 bursts) are not penalised
      indel2: insertion/deletion events >= 2 bp per kb in the window (1-bp indels = HiFi homopolymer errors)
      whole-read divergence: NM / aligned length (if the NM tag is present)
Per site: number of alt/ref reads, medians (mismatch metrics) and fractions (split, clip) for alt and ref reads, and
flags (thresholds to be calibrated on known real / artefact sites; see --help):
  excess_mm   median alt mm_nocand - median ref mm_nocand  > --max-excess-mm  (per kb)
  dense_mm    median alt mm_all - median ref mm_all > --max-excess-mm-all (per kb; catches blocks where every difference
              of the misplaced copy is itself a candidate site; real Dim2 bursts reach ~7 SNPs per kb)
  split       fraction of alt reads split > --max-split  and exceeds the ref reads' fraction by > --min-diff
  clip        fraction of alt reads clipped near the site > --max-clip  and exceeds the ref reads' by > --min-diff
  pass = no flag. Sites without ref reads (fixed in a colony) are judged on alt reads alone (ref side treated as 0).
Input: --sites BED (chrom start end ref alt ...; header lines starting with # ignored). Output: TSV (--out).
"""
import argparse, statistics, sys
import numpy as np
import pysam

ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
ap.add_argument("--bam", required=True); ap.add_argument("--ref", required=True)
ap.add_argument("--sites", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--candidates", default="", help="BED of all candidate sites of the sample (default: --sites)")
ap.add_argument("--min-mapq", type=int, default=20); ap.add_argument("--min-baseq", type=int, default=20)
ap.add_argument("--window", type=int, default=500)
ap.add_argument("--min-clip", type=int, default=50); ap.add_argument("--clip-dist", type=int, default=500)
ap.add_argument("--max-excess-mm", type=float, default=2.0)
ap.add_argument("--max-excess-mm-all", type=float, default=10.0)
ap.add_argument("--max-split", type=float, default=0.5); ap.add_argument("--max-clip", type=float, default=0.5)
ap.add_argument("--min-diff", type=float, default=0.3)
a = ap.parse_args()


def read_bed(p):
    out = []
    for l in open(p):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        out.append((f[0], int(f[2]), f[3].upper(), f[4].upper(), f))
    return out


sites = read_bed(a.sites)
cand = {}
for c, pos, *_ in (read_bed(a.candidates) if a.candidates else sites):
    cand.setdefault(c, set()).add(pos - 1)            # 0-based
bam = pysam.AlignmentFile(a.bam)
fa = pysam.FastaFile(a.ref)
W = a.window
SKIP = 0x4 | 0x100 | 0x200 | 0x400


def med(v):
    return round(statistics.median(v), 2) if v else "NA"


def frac(v):
    return round(sum(v) / len(v), 3) if v else "NA"


def read_metrics(r, p0, ws, we, wref, cset):
    """allele at p0 (or None), mismatches excl. site / excl. candidates, aligned window bp, indel>=2 events, clip"""
    seq = r.query_sequence; qual = r.query_qualities
    if seq is None:
        return None
    rpos, qpos = r.reference_start, 0
    base = None; mm_all = mm_nc = cov = ind2 = 0
    for op, l in r.cigartuples:
        if op in (0, 7, 8):
            s, e = max(rpos, ws), min(rpos + l, we)
            if s < e:
                q0 = qpos + (s - rpos)
                rs = np.frombuffer(seq[q0:q0 + (e - s)].upper().encode(), dtype="S1")
                fs = np.frombuffer(wref[s - ws:e - ws].encode(), dtype="S1")
                diff = np.nonzero(rs != fs)[0] + s
                cov += e - s
                for d in diff:
                    if d == p0:
                        continue
                    mm_all += 1
                    if d not in cset:
                        mm_nc += 1
            if rpos <= p0 < rpos + l:
                qi = qpos + (p0 - rpos)
                if qual is None or qual[qi] >= a.min_baseq:
                    base = seq[qi].upper()
            rpos += l; qpos += l
        elif op == 1:
            if ws <= rpos < we and l >= 2:
                ind2 += 1
            qpos += l
        elif op in (2, 3):
            if op == 2 and rpos < we and rpos + l > ws and l >= 2:
                ind2 += 1
            rpos += l
        elif op == 4:
            qpos += l
    ct = r.cigartuples
    lclip = ct[0][1] if ct[0][0] in (4, 5) else 0
    rclip = ct[-1][1] if ct[-1][0] in (4, 5) else 0
    clip = ((lclip >= a.min_clip and p0 - r.reference_start <= a.clip_dist) or
            (rclip >= a.min_clip and r.reference_end - p0 <= a.clip_dist))
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    alen = r.reference_length or 0
    return {"base": base, "mm_all": 1000 * mm_all / cov if cov else None, "mm_nc": 1000 * mm_nc / cov if cov else None,
            "ind2": 1000 * ind2 / cov if cov else None, "split": r.has_tag("SA"), "clip": clip,
            "div": 1000 * nm / alen if nm is not None and alen else None}


cols = ["chrom", "pos", "ref", "alt", "n_alt", "n_ref", "alt_mm_all_kb", "ref_mm_all_kb", "alt_mm_nocand_kb",
        "ref_mm_nocand_kb", "alt_indel2_kb", "ref_indel2_kb", "alt_div_kb", "ref_div_kb", "alt_split", "ref_split",
        "alt_clip", "ref_clip", "flags", "pass"]
n_pass = 0
with open(a.out, "w") as out:
    out.write("\t".join(cols) + "\n")
    for c, pos, ref, alt, _ in sites:
        p0 = pos - 1
        ws, we = max(0, p0 - W), p0 + W + 1
        wref = fa.fetch(c, ws, we).upper()
        we = ws + len(wref)
        cset = cand.get(c, set())
        A, R = [], []
        for r in bam.fetch(c, p0, p0 + 1):
            if r.flag & SKIP or r.mapping_quality < a.min_mapq or not r.cigartuples:
                continue
            m = read_metrics(r, p0, ws, we, wref, cset)
            if m is None or m["base"] is None:
                continue
            (A if m["base"] == alt else R if m["base"] == ref else []).append(m)
        g = lambda L, k: [x[k] for x in L if x[k] is not None]
        row = {"chrom": c, "pos": pos, "ref": ref, "alt": alt, "n_alt": len(A), "n_ref": len(R),
               "alt_mm_all_kb": med(g(A, "mm_all")), "ref_mm_all_kb": med(g(R, "mm_all")),
               "alt_mm_nocand_kb": med(g(A, "mm_nc")), "ref_mm_nocand_kb": med(g(R, "mm_nc")),
               "alt_indel2_kb": med(g(A, "ind2")), "ref_indel2_kb": med(g(R, "ind2")),
               "alt_div_kb": med(g(A, "div")), "ref_div_kb": med(g(R, "div")),
               "alt_split": frac(g(A, "split")), "ref_split": frac(g(R, "split")),
               "alt_clip": frac(g(A, "clip")), "ref_clip": frac(g(R, "clip"))}
        fl = []
        num = lambda v: 0.0 if v == "NA" else float(v)
        if A:
            if num(row["alt_mm_nocand_kb"]) - num(row["ref_mm_nocand_kb"]) > a.max_excess_mm:
                fl.append("excess_mm")
            if num(row["alt_mm_all_kb"]) - num(row["ref_mm_all_kb"]) > a.max_excess_mm_all:
                fl.append("dense_mm")
            if num(row["alt_split"]) > a.max_split and num(row["alt_split"]) - num(row["ref_split"]) > a.min_diff:
                fl.append("split")
            if num(row["alt_clip"]) > a.max_clip and num(row["alt_clip"]) - num(row["ref_clip"]) > a.min_diff:
                fl.append("clip")
        else:
            fl.append("no_alt_reads")
        row["flags"] = ",".join(fl) or "-"; row["pass"] = int(not fl); n_pass += row["pass"]
        out.write("\t".join(str(row[k]) for k in cols) + "\n")
print(f"{a.sites}: {len(sites)} sites, {n_pass} pass, {len(sites) - n_pass} flagged -> {a.out}", file=sys.stderr)
