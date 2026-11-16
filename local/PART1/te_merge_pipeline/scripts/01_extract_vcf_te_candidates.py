#!/usr/bin/env python3
"""
01_extract_vcf_te_candidates.py

Parse a pbsv VCF and pull out TE-sized INS/DEL/DUP events as a FASTA (for
alignment against the TE consensus library) plus a companion TSV of SV
metadata.

Also computes variant allele frequency (VAF) from the genotype's AD (allele
depth) field: VAF = alt_depth / (ref_depth + alt_depth).

If a VCF record has more than one genotype/sample column, only 
--sample-column-index (default 0, i.e. the first) is used -- 
summing across columns blindly risks conflating genuinely different 
biological samples. A warning is printed once if a VCF has multiple 
genotype columns, so you can confirm the first one is actually
the sample you want, or pass a different index.

Usage:
    python 01_extract_vcf_te_candidates.py \
        --vcf 1_IPO323-WT_18C_R1_SC4.pbsv.vcf \
        --sample 1_IPO323-WT_18C_R1_SC4 \
        --min-len 200 --max-len 20000 --svtypes INS,DEL,DUP --ref <WT-parent assembly> \
        --out-fasta 1_IPO323-WT_18C_R1_SC4.te_candidates.fasta \
        --out-tsv   1_IPO323-WT_18C_R1_SC4.te_candidates.tsv

Notes:
  - DEL is included by default (TE loss relative to reference) but if you want
    INS-only for the hypermutation/derepression side of the analysis (--svtypes INS).
  - --sites-only (joint multi-sample VCF): no genotype column is read; vaf / alt_reads are NA and the
    genotypes column is empty. Used for the joint pbsv call, where the TE annotation is per site and the
    per-sample support comes from the joint AD downstream (TE_00_inputs.py).
  - DUP (tandem duplication, a TE gain called as DUP by pbsv) has a symbolic
    ALT (<DUP>), so its sequence is taken from the reference: the duplicated
    segment POS+1..POS+SVLEN of --ref (the WT-parent assembly the VCF was
    called against). --ref is required when DUP is in --svtypes.
"""
import argparse, sys, gzip


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def parse_info(info_str):
    d = {}
    for field in info_str.split(";"):
        if "=" in field:
            k, v = field.split("=", 1)
            d[k] = v
        else:
            d[field] = True
    return d


def compute_vaf(fmt_str, geno_str):
    """Returns (vaf_percent, alt_reads) from a GT:AD:DP-style genotype,
    or (None, None) if AD isn't present/parseable."""
    fmt_fields = fmt_str.split(":")
    geno_fields = geno_str.split(":")
    if "AD" not in fmt_fields:
        return None, None
    ad_idx = fmt_fields.index("AD")
    if ad_idx >= len(geno_fields):
        return None, None
    ad_raw = geno_fields[ad_idx]
    try:
        ad_vals = [int(x) for x in ad_raw.split(",")]
    except ValueError:
        return None, None
    if len(ad_vals) < 2:
        return None, None
    ref_depth = ad_vals[0]
    alt_depth = sum(ad_vals[1:])  # sum any additional ALT alleles (multi-allelic)
    total = ref_depth + alt_depth
    if total == 0:
        return None, alt_depth
    vaf = 100.0 * alt_depth / total
    return vaf, alt_depth


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--sample", required=True, help="sample/line name to stamp on records")
    ap.add_argument("--min-len", type=int, default=200)
    ap.add_argument("--max-len", type=int, default=20000)
    ap.add_argument("--svtypes", default="INS,DEL,DUP", help="comma list of SVTYPEs to keep")
    ap.add_argument("--ref", default=None,
                    help="reference FASTA the VCF was called against (needed for DUP sequences)")
    ap.add_argument("--sample-column-index", type=int, default=0,
                     help="which genotype column to use for AD/DP, if the VCF has more "
                          "than one (0 = first, default)")
    ap.add_argument("--sites-only", action="store_true",
                    help="joint multi-sample VCF: annotate sites only, no VAF/AD (vaf and alt_reads = NA)")
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-tsv", required=True)
    args = ap.parse_args()

    keep_types = set(args.svtypes.split(","))
    if "DUP" in keep_types and not args.ref:
        sys.exit("--ref is required when DUP is in --svtypes")
    genome = read_fasta(args.ref) if "DUP" in keep_types else {}

    n_seen = 0
    n_kept = 0
    n_no_vaf = 0
    warned_multi_geno = False
    opener = gzip.open if args.vcf.endswith(".gz") else open      # pipeline v2 VCFs are bgzipped
    with opener(args.vcf, "rt") as vcf, open(args.out_fasta, "w") as fa, open(args.out_tsv, "w") as tsv:
        tsv.write("\t".join(["sample", "chrom", "pos", "end", "svid", "svtype",
                              "svlen", "vaf", "alt_reads", "genotypes", "seq_len"]) + "\n")
        for line in vcf:
            if line.startswith("#"):
                continue
            n_seen += 1
            fields = line.rstrip("\n").split("\t")
            chrom, pos, svid, ref, alt, qual, filt, info = fields[:8]
            fmt = fields[8] if len(fields) > 8 else ""
            genos = fields[9:] if len(fields) > 9 and not args.sites_only else []

            if len(genos) > 1 and not warned_multi_geno:
                sys.stderr.write(
                    f"[{args.sample}] NOTE: this VCF has {len(genos)} genotype columns per "
                    f"record -- using column index {args.sample_column_index} for VAF/AD. "
                    f"Pass --sample-column-index if that's not the right one.\n"
                )
                warned_multi_geno = True

            if filt not in ("PASS", "."):
                continue

            info_d = parse_info(info)
            svtype = info_d.get("SVTYPE", "")
            if svtype not in keep_types:
                continue

            end = info_d.get("END", pos)
            svlen_raw = info_d.get("SVLEN", "0")
            svlen = int(svlen_raw.split(",")[0])  # first allele if multi-allelic
            abs_len = abs(svlen)
            if abs_len < args.min_len or abs_len > args.max_len:
                continue

            # Sequence to align to the TE consensus library:
            #   INS -> ALT carries the inserted sequence (drop the anchor base)
            #   DEL -> REF carries the deleted sequence (drop the anchor base)
            #   DUP -> symbolic ALT; the duplicated segment POS+1..POS+SVLEN of the reference
            if svtype == "INS":
                seq = alt[1:] if len(alt) > 1 else alt
            elif svtype == "DEL":
                seq = ref[1:] if len(ref) > 1 else ref
            elif svtype == "DUP":
                if chrom not in genome:
                    sys.stderr.write(f"[{args.sample}] WARNING: {chrom} not in --ref, DUP {svid} skipped\n")
                    continue
                p0 = int(pos)
                seq = genome[chrom][p0:p0 + abs_len]
            else:
                continue

            if len(seq) < args.min_len:
                continue

            vaf, alt_reads = (None, None)
            if fmt and args.sample_column_index < len(genos):
                vaf, alt_reads = compute_vaf(fmt, genos[args.sample_column_index])
            if vaf is None:
                n_no_vaf += 1
            vaf_str = f"{vaf:.2f}" if vaf is not None else "NA"
            alt_reads_str = str(alt_reads) if alt_reads is not None else "NA"

            header = (f"{args.sample}__{svid}__{chrom}__{pos}__{svtype}__{svlen}"
                      f"__{vaf_str}__{alt_reads_str}")
            fa.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                fa.write(seq[i:i + 80] + "\n")

            tsv.write("\t".join([args.sample, chrom, str(pos), str(end), svid, svtype,
                                  str(svlen), vaf_str, alt_reads_str, ";".join(genos),
                                  str(len(seq))]) + "\n")
            n_kept += 1

    sys.stderr.write(f"[{args.sample}] scanned {n_seen} records, kept {n_kept} "
                      f"TE-sized {args.svtypes} candidates ({n_no_vaf} without a usable "
                      f"AD field for VAF) -> {args.out_fasta}\n")


if __name__ == "__main__":
    main()
