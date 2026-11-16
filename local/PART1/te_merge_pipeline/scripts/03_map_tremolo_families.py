#!/usr/bin/env python3
"""
03_map_tremolo_families.py

Resolve TrEMOLO's pseudo TE IDs (TrEMOLOTE##) back to real TE family names
using the per-sample LIST_HEADER_DB_TE.csv, and rewrite TE_INFOS.bed into
the same BED schema produced by 02_paf_to_bed.py so the two callers can be
merged directly in step 4 -- with three extra trailing columns (freq,
freq_with_clipped, n_reads) that only exist on the TrEMOLO side.

Column semantics, since TrEMOLO's TE_INFOS.bed and the VCF/consensus-lib
alignment use "coverage" and "frequency" for genuinely different things:
  - qcov here is psize_TE -- the % of the TE consensus this copy spans.
    That's the actual analog of the VCF side's qcov (from minimap2), which
    is likewise "% of the query aligned to the TE consensus".
  - freq / freq_with_clipped are TrEMOLO's FREQ / FREQ_WITH_CLIPPED columns
    -- the % of reads at that locus supporting the insertion (i.e. its
    population/allele frequency within the sample, not a coverage metric).
    A low value here (e.g. 2-5%) means a genuinely low-frequency/rare copy,
    not a poor alignment -- useful signal, not a filtering criterion by
    itself. Step 6 uses freq_with_clipped (not freq) as the frequency
    metric it reports downstream, since clipped-read support is often the
    more accurate signal right at an insertion breakpoint.
  - n_reads is TrEMOLO's raw RS (read support) count -- the actual number
    of reads behind the freq/freq_with_clipped percentages, kept as-is for
    when you want absolute depth rather than a percentage.

Note: LIST_HEADER_DB_TE.csv lives per-sample under each
results/<sample>.ccs.merged/ directory -- always pair it with the
TE_INFOS.bed from the *same* directory, the pseudo-ID numbering is not
guaranteed to be stable across samples/runs.

Usage:
    python 03_map_tremolo_families.py \
        --te-infos results/1_IPO323-WT_18C_R1_SC4.ccs.merged/TE_INFOS.bed \
        --header-db results/1_IPO323-WT_18C_R1_SC4.ccs.merged/LIST_HEADER_DB_TE.csv \
        --sample 1_IPO323-WT_18C_R1_SC4 \
        --out-bed 1_IPO323-WT_18C_R1_SC4.tremolo_te.bed
"""
import argparse, csv, sys


def load_header_db(path):
    mapping = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            orig = row["original"].split("=>", 1)[-1].strip()
            pseudo = row["pseudo"].split("=>", 1)[-1].strip()
            mapping[pseudo] = orig
    return mapping


def safe_float(value, default=0.0):
    """TrEMOLO's TSV uses literal 'NONE' (and sometimes '') for missing
    numeric fields -- these are truthy strings, so a plain `x or default`
    doesn't catch them. Anything that doesn't parse as a float falls back
    to `default` instead of crashing the whole run."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--te-infos", required=True)
    ap.add_argument("--header-db", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out-bed", required=True)
    ap.add_argument("--min-pident", type=float, default=0.0,
                     help="optional extra filter on TrEMOLO's own pident column (0-100)")
    ap.add_argument("--min-freq", type=float, default=0.0,
                     help="optional min FREQ (%% reads supporting) filter")
    args = ap.parse_args()

    fam_map = load_header_db(args.header_db)

    n_seen = n_unmapped = n_kept = n_bad_size = n_used_sv_size = 0
    with open(args.te_infos) as fh, open(args.out_bed, "w") as out:
        reader = csv.DictReader(fh, delimiter="\t")
        out.write("\t".join(["#chrom", "start", "end", "TE_family", "strand", "length",
                              "sample", "svid", "svtype", "pident", "qcov", "source",
                              "freq", "freq_with_clipped", "n_reads"]) + "\n")
        for row in reader:
            n_seen += 1
            te_id_field = row["TE|ID"]
            if "|" in te_id_field:
                pseudo, svid = te_id_field.split("|", 1)
            else:
                pseudo, svid = te_id_field, ""
            family = fam_map.get(pseudo)
            if family is None:
                n_unmapped += 1
                family = pseudo  # fall back rather than silently dropping the record

            pident = safe_float(row.get("pident"), default=0.0)
            freq = safe_float(row.get("FREQ"), default=0.0)
            freq_with_clipped = safe_float(row.get("FREQ_WITH_CLIPPED"), default=0.0)
            if pident < args.min_pident or freq < args.min_freq:
                continue

            chrom = row["#chrom"]
            start = int(row["start"])
            end = int(row["end"])
            # NOTE: start/end here are TrEMOLO's insertion SITE on the
            # reference (a ~1bp breakpoint), not the TE's actual span --
            # fine for position matching in step 4, but useless as a length
            # fallback. SIZE_TE is the real TE length; if that's missing
            # ("NONE" or unparseable), fall back to SV_SIZE (also a real
            # size estimate from TrEMOLO) before giving up and writing "NA"
            # rather than a fabricated ~1bp value.
            length_val = safe_float(row.get("SIZE_TE"), default=None)
            fallback_used = None
            if length_val is None:
                length_val = safe_float(row.get("SV_SIZE"), default=None)
                if length_val is not None:
                    fallback_used = "SV_SIZE"
            if length_val is None:
                n_bad_size += 1
                length = "NA"
            else:
                if fallback_used:
                    n_used_sv_size += 1
                length = str(int(length_val))

            strand = row.get("strand", ".")
            svtype = row.get("TYPE", "INS")
            # qcov = the actual query/consensus coverage analog -- what
            # fraction of the TE consensus this copy spans (psize_TE).
            # NOT a read-support frequency -- FREQ/FREQ_WITH_CLIPPED are
            # genuinely different metrics and are their own columns below.
            qcov_val = safe_float(row.get("psize_TE"), default=None)
            qcov = f"{qcov_val:.2f}" if qcov_val is not None else "NA"

            n_reads_val = safe_float(row.get("RS"), default=None)
            n_reads = str(int(n_reads_val)) if n_reads_val is not None else "NA"

            out.write("\t".join([chrom, str(start), str(end), family, strand, length,
                                  args.sample, svid, svtype, f"{pident:.2f}", qcov,
                                  "TrEMOLO", f"{freq:.2f}", f"{freq_with_clipped:.2f}",
                                  n_reads]) + "\n")
            n_kept += 1

    sys.stderr.write(f"[{args.sample}] {n_seen} TrEMOLO records, "
                      f"{n_unmapped} pseudo-IDs missing from header DB (kept as pseudo name), "
                      f"{n_used_sv_size} had non-numeric SIZE_TE and fell back to SV_SIZE, "
                      f"{n_bad_size} had neither a usable SIZE_TE nor SV_SIZE (length written as NA), "
                      f"{n_kept} written -> {args.out_bed}\n")


if __name__ == "__main__":
    main()
