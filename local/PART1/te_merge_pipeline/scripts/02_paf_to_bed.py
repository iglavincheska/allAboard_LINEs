#!/usr/bin/env python3
"""
02_paf_to_bed.py

Turn a minimap2 PAF (candidate SV sequences from step 1 vs your TE consensus
library, ZymTri_2023.manCurTE.v1_0.fasta) into a BED of TE-annotated SVs.

Run the alignment first, e.g.:
    minimap2 -x asm20 --secondary=no -N 5 -c \
        ZymTri_2023.manCurTE.v1_0.fasta \
        sample.te_candidates.fasta \
        > sample.te_candidates.paf

(asm20 tolerates the ~10-15% divergence you're seeing in TrEMOLO's own
pident column; adjust -x if you want something stricter/looser.)

Coordinates: an INSERTION doesn't exist in the reference at all, so its
true reference-genome footprint is the single breakpoint, not the TE's
length -- `end` is written as `start + 1` for INS, matching TrEMOLO's own
1bp insertion-site convention (this also keeps steps 4/5's window-based
matching symmetric between the two callers. DELETIONS do span real reference 
bases, so `end = start + svlen` is kept for those; DUPs too (the duplicated 
segment), so a TrEMOLO insertion site at either end of the duplication still 
falls within the merge window. The actual TE length is preserved either way 
in the `length` column, independent of the bed span.

Usage:
    python 02_paf_to_bed.py --paf sample.te_candidates.paf \
        --min-pident 70 --min-qcov 80 \
        --out-bed sample.vcf_te.bed

Output schema (shared with script 03 so the two callers merge cleanly,
via combine_low_confidence.py's column-union handling for the columns that
only exist on one side):
    #chrom  start  end  TE_family  strand  length  sample  svid  svtype  pident  qcov  source  vaf  alt_reads
"""
import argparse, sys
from collections import defaultdict


def parse_paf_line(line):
    f = line.rstrip("\n").split("\t")
    return {
        "qname": f[0], "qlen": int(f[1]), "qstart": int(f[2]), "qend": int(f[3]),
        "strand": f[4], "tname": f[5], "tlen": int(f[6]),
        "tstart": int(f[7]), "tend": int(f[8]),
        "nmatch": int(f[9]), "alen": int(f[10]), "mapq": int(f[11]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paf", required=True)
    ap.add_argument("--min-pident", type=float, default=70.0)
    ap.add_argument("--min-qcov", type=float, default=80.0)
    ap.add_argument("--out-bed", required=True)
    args = ap.parse_args()

    hits = defaultdict(list)
    with open(args.paf) as fh:
        for line in fh:
            a = parse_paf_line(line)
            hits[a["qname"]].append(a)

    n_written = 0
    with open(args.out_bed, "w") as out:
        out.write("\t".join(["#chrom", "start", "end", "TE_family", "strand", "length",
                              "sample", "svid", "svtype", "pident", "qcov", "source",
                              "vaf", "alt_reads"]) + "\n")
        for qname, alns in hits.items():
            best = None
            best_score = -1.0
            for a in alns:
                pident = 100.0 * a["nmatch"] / a["alen"] if a["alen"] else 0.0
                qcov = 100.0 * (a["qend"] - a["qstart"]) / a["qlen"] if a["qlen"] else 0.0
                if pident < args.min_pident or qcov < args.min_qcov:
                    continue
                score = pident * qcov
                if score > best_score:
                    best_score = score
                    best = (a, pident, qcov)
            if best is None:
                continue
            a, pident, qcov = best
            try:
                sample, svid, chrom, pos, svtype, svlen, vaf_str, alt_reads_str = qname.split("__")
            except ValueError:
                sys.stderr.write(f"WARNING: could not parse header {qname!r}, skipping\n")
                continue
            pos = int(pos)
            svlen = abs(int(svlen))
            # DEL and DUP span reference bases (deleted / duplicated segment); INS = 1-bp site
            end = pos + svlen if svtype in ("DEL", "DUP") else pos + 1
            out.write("\t".join([chrom, str(pos), str(end), a["tname"], a["strand"],
                                  str(svlen), sample, svid, svtype,
                                  f"{pident:.2f}", f"{qcov:.2f}", "VCF",
                                  vaf_str, alt_reads_str]) + "\n")
            n_written += 1

    sys.stderr.write(f"Wrote {n_written} TE-annotated VCF SVs -> {args.out_bed}\n")


if __name__ == "__main__":
    main()
