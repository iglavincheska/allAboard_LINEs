#!/usr/bin/env python3
"""Build a STRANDED, locus-level TElocal TE index (GTF) from the curated TE bed
(chrom, start0, end, family) + the Earl Grey GFF (strand, class).

Why: the earlier locInd came from the 4-column bed, so every TE copy was put on
'+' (bed2TElocalGTF.sh placeholder). With a stranded library that would assign
antisense reads to minus-strand copies and drop sense reads. Strand is taken
from the GFF by exact coordinate match (bed start+1 == gff start, end == end).

gene_id format is unchanged (FAMILY_chrom_start_end) so downstream scripts keep
working; class_id stays "TE" unless --real-class is given.
"""
import argparse, sys, collections
ap = argparse.ArgumentParser()
ap.add_argument("--bed", required=True); ap.add_argument("--gff", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--real-class", action="store_true")
a = ap.parse_args()

gff = {}
for l in open(a.gff):
    if l.startswith("#") or not l.strip(): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    name = next((x[5:] for x in f[8].split(";") if x.startswith("Name=")), "")
    gff[(f[0], int(f[3]), int(f[4]))] = (f[6], f[2], name)

n = 0; miss = []; fam_mismatch = 0; strands = collections.Counter()
with open(a.out, "w") as out:
    for l in open(a.bed):
        if not l.strip() or l.startswith(("#", "track")): continue
        f = l.rstrip("\n").split("\t")
        chrom, s, e, fam = f[0], int(f[1]) + 1, int(f[2]), f[3]
        hit = gff.get((chrom, s, e))
        if hit is None: miss.append(f"{chrom}:{s}-{e} {fam}"); continue
        strand, cls, gname = hit
        if gname and gname.upper() != fam.upper(): fam_mismatch += 1
        cid = f"{fam}_{chrom}_{s}_{e}"
        klass = cls if a.real_class else "TE"
        out.write("\t".join([chrom, "custom", "exon", str(s), str(e), ".", strand, ".",
                  f'gene_id "{cid}"; transcript_id "{cid}"; family_id "{fam}"; class_id "{klass}";']) + "\n")
        n += 1; strands[strand] += 1
tot = n + len(miss)
print(f"{a.out}: {n}/{tot} copies written, strands {dict(strands)}, family-name mismatches {fam_mismatch}")
if miss:
    print(f"WARNING: {len(miss)} bed copies without an exact GFF match (not written), e.g. {miss[:5]}")
    if len(miss) / tot > 0.01: sys.exit("ERROR: >1% unmatched - check that bed and gff come from the same Earl Grey run")
