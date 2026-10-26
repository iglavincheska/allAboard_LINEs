#!/usr/bin/env python3
"""
Strand-specific RNA coverage along every copy of one TE family, two ways:
  unique   reads with NH == 1 only            -> copy-specific; shared stretches look empty
  nh       every alignment weighted 1/NH      -> each read contributes 1 in total, spread over the
                                                 copies it maps to; family-level profile, not copy-resolved
dUTP library: transcript strand = opposite of read 1 (read 2 = transcript strand). Reported separately
for reads sense and antisense to the copy. Coverage = aligned bases per position (both mates), in
CPM-scaled units (per million uniquely mapped reads, from STAR Log.final.out), averaged over bins.
Positions are given in transcript orientation from the copy's 5' end AND from its 3' end, so
5'-truncated copies can be aligned at their 3' end.

  python te_coverage_profile.py --bam S.Aligned.sortedByCoord.bam --log S.Log.final.out \
      --gtf REF.TE.stranded.locInd.gtf --family ZYMTRI_2023_FAMILY_1058 --bin 25 --sample S --out S.tsv
"""
import argparse, re, sys
import numpy as np, pysam

ap = argparse.ArgumentParser()
ap.add_argument("--bam", required=True); ap.add_argument("--log", required=True)
ap.add_argument("--gtf", required=True); ap.add_argument("--family", required=True)
ap.add_argument("--sample", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--bin", type=int, default=25)
a = ap.parse_args()

uniq = None
for l in open(a.log):
    if "Uniquely mapped reads number" in l: uniq = float(l.split("|")[1])
if not uniq: sys.exit("no 'Uniquely mapped reads number' in " + a.log)
scale = 1e6 / uniq

copies = []
for l in open(a.gtf):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or f"family_id \"{a.family}\"" not in f[8]: continue
    cid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
    copies.append((cid, f[0], int(f[3]) - 1, int(f[4]), f[6]))     # 0-based half-open
if not copies: sys.exit(f"no copies of {a.family} in {a.gtf}")

bam = pysam.AlignmentFile(a.bam)
out = open(a.out, "w")
out.write("sample\tcopy\tchrom\tstart\tend\tstrand\tcopy_len\tbin\tfrom5p\tfrom3p\t"
          "unique_sense\tunique_antisense\tnh_sense\tnh_antisense\n")
for cid, ch, s, e, strand in copies:
    L = e - s
    cov = np.zeros((4, L))                    # unique sense, unique anti, nh sense, nh anti
    for r in bam.fetch(ch, s, e):
        if r.is_unmapped or r.is_qcfail or r.is_supplementary: continue
        nh = r.get_tag("NH") if r.has_tag("NH") else 1
        tstrand = "+" if (r.is_read1 == r.is_reverse) else "-"      # dUTP: read1 antisense
        if not r.is_paired: tstrand = "-" if r.is_reverse else "+"
        k = 0 if tstrand == strand else 1
        w = 1.0 / nh
        for bs, be in r.get_blocks():
            lo, hi = max(bs, s) - s, min(be, e) - s
            if hi <= lo: continue
            if nh == 1: cov[k, lo:hi] += 1.0
            cov[2 + k, lo:hi] += w
    if strand == "-": cov = cov[:, ::-1]      # transcript orientation 5'->3'
    cov *= scale
    for b0 in range(0, L, a.bin):
        m = cov[:, b0:b0 + a.bin].mean(axis=1)
        out.write(f"{a.sample}\t{cid}\t{ch}\t{s}\t{e}\t{strand}\t{L}\t{b0 // a.bin}\t{b0}\t{L - b0 - min(a.bin, L - b0)}\t"
                  + "\t".join(f"{x:.4g}" for x in m) + "\n")
out.close()
print(f"{a.sample}: {len(copies)} copies of {a.family} -> {a.out}")
