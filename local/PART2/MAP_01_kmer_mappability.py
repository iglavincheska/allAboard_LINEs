#!/usr/bin/env python3
"""k-mer mappability of the IPO323 WT parent genome and of its TE copies / genes (PART2: Supp Table 5 = per-copy
mappability of pilot / passenger / other TEs; also read by the ChIP scripts, Supp Fig 10a, 11a).
Moved from FINAL/local/CHIP_01_kmer_mappability.py (same method, thresholds and output files). Default run = the
IPO323 WT parent only (all PART2 needs); the evolved single colony (Supp Fig 11a, CHIP_03) is run by naming it.

Mappability  a position is uniquely mappable when the k-mer starting there (KMER bp, the read length) occurs once in
             the genome, both strands counted (canonical k-mer = min of the forward and reverse-complement hash;
             exact matches only, as genmap -E 0). k-mers containing N or spanning two chromosomes are not mappable.
             Hash = 64-bit polynomial rolling hash (collisions ~ 1e-11 per pair at this genome size).
Per feature  % of the positions of the feature (k-mer start inside the feature) that are uniquely mappable.
Features     Earl Grey TE copies (filteredRepeats.gff, no simple repeats / low complexity), group = passenger
             (fam_148 / 164 / 1222), pilot (fam_1058) or other TEs; genes (lifted gene annotation).
Inputs       data/00_genomes/post_evol_assemblies/ragtag/<GENOME>.clean.fasta, data/01_annotations/new_parent_assemblies/
Outputs      local/out/CHIP/kmer_mappability_<GENOME>_k<KMER>.tsv   per feature: chrom, start, end, strand, type,
                                                                   family, group, length, pct_unique_kmer
             local/out/CHIP/kmer_mappability_<GENOME>_k<KMER>.bedgraph.gz  unique (1) / not (0) runs per position
             local/out/CHIP/features_<GENOME>.bed   the same features as BED6 (name = copy id) for the Euler job
Run: python MAP_01_kmer_mappability.py                          (IPO323_WT_parent; ~ 1-2 min, ~ 2 GB RAM)
     python MAP_01_kmer_mappability.py IPO323_WT_18C_R3_SC2     (evolved single colony, for CHIP_03 / Supp Fig 11a)
"""
import os
import sys
import re
import gzip
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "CHIP")
DEFAULT_GENOMES = ["IPO323_WT_parent"]   # run when no genome is named (PART2)
GENOMES = {   # genome -> (FASTA, TE GFF, gene GFF or None)
    "IPO323_WT_parent": (f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_parent.clean.fasta",
                         f"{WP2}/data/01_annotations/new_parent_assemblies/IPO323_WT_parent.renamed.clean.filteredRepeats.gff",
                         f"{WP2}/data/01_annotations/new_parent_assemblies/IPO323_WT_parent.renamed.clean.genesLifted.gff"),
    # evolved single colony WT 18C R3 SC2 (own assembly; carries the new insertions) - Supp Fig 11a
    "IPO323_WT_18C_R3_SC2": (f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_18C_R3_sc.renamed.clean.fa",
                             f"{WP2}/data/01_annotations/new_parent_assemblies/IPO323_WT_18C_R3_sc.renamed.clean.filteredRepeats.gff",
                             f"{WP2}/data/01_annotations/new_parent_assemblies/IPO323_WT_18C_R3_sc.renamed.clean.genesLifted.gff"),
}
KMER = 150               # read length of the ChIP-seq (2 x 150 bp)
WRITE_BEDGRAPH = True
NOT_TE = {"Simple_repeat", "Low_complexity", "ARTEFACT", "Satellite", "rRNA", "tRNA", "snRNA"}
PASSENGER = {"148", "164", "1222"}
PILOT = {"1058"}
BASE = np.uint64(1000003)
ENC = np.full(256, 4, np.uint8)
for i, ch in enumerate(b"ACGT"):
    ENC[ch] = i
    ENC[ord(chr(ch).lower())] = i


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def kmer_hashes(codes, k):
    """codes: uint8 0-3 (4 = N); returns uint64 hash of the k-mer starting at each position (len - k + 1) and a
    validity mask (no N)."""
    n = len(codes) - k + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, bool)
    c = codes.astype(np.uint64) + np.uint64(1)
    h = np.zeros(n, np.uint64)
    with np.errstate(over="ignore"):
        for j in range(k):
            h = h * BASE + c[j:j + n]
    bad = np.convolve((codes == 4).astype(np.int32), np.ones(k, np.int32), mode="valid") > 0
    return h, ~bad


def main():
    os.makedirs(OUT, exist_ok=True)
    todo = sys.argv[1:] or DEFAULT_GENOMES
    for gname in todo:
        if gname not in GENOMES:
            sys.exit(f"unknown genome {gname}; choose from {list(GENOMES)}")
        fa, te_gff, gene_gff = GENOMES[gname]
        seqs = read_fasta(fa)
        names = list(seqs)
        fw, rv, ok, offs = [], [], [], {}
        pos = 0
        for nm in names:
            s = np.frombuffer(seqs[nm].encode(), np.uint8)
            codes = ENC[s]
            rc = np.where(codes == 4, 4, 3 - codes)[::-1].astype(np.uint8)
            hf, vf = kmer_hashes(codes, KMER)
            hr, _ = kmer_hashes(rc, KMER)
            hr = hr[::-1]                                      # k-mer starting at i on + = rc k-mer ending at i
            fw.append(hf)
            rv.append(hr)
            ok.append(vf)
            offs[nm] = (pos, len(hf), len(codes))
            pos += len(hf)
            print(f"  {nm}: {len(codes):,} bp")
        hf, hr, ok = np.concatenate(fw), np.concatenate(rv), np.concatenate(ok)
        can = np.minimum(hf, hr)
        del hf, hr
        v = can[ok]
        u, inv, cnt = np.unique(v, return_inverse=True, return_counts=True)
        uniq = np.zeros(len(can), bool)
        uniq[np.flatnonzero(ok)] = cnt[inv] == 1
        del u, inv, cnt, v, can
        print(f"{gname}: {100 * uniq.mean():.1f} % of positions uniquely mappable at k = {KMER}")

        per_chrom = {}
        for nm, (o, n, L) in offs.items():
            m = np.zeros(L, bool)
            m[:n] = uniq[o:o + n]
            per_chrom[nm] = m
        if WRITE_BEDGRAPH:
            with gzip.open(os.path.join(OUT, f"kmer_mappability_{gname}_k{KMER}.bedgraph.gz"), "wt") as fh:
                for nm, m in per_chrom.items():
                    ch = np.flatnonzero(np.diff(np.r_[-1, m.astype(np.int8), -1]) != 0)
                    for a, b in zip(ch[:-1], ch[1:]):
                        fh.write(f"{nm}\t{a}\t{b}\t{int(m[a])}\n")

        rows = []
        for path, kind in ((te_gff, "TE"), (gene_gff, "gene")):
            if not path or not os.path.exists(path):
                continue
            for line in open(path):
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[0] not in per_chrom:
                    continue
                if kind == "TE" and f[2] in NOT_TE:
                    continue
                if kind == "gene" and f[2] != "gene":
                    continue
                s, e = int(f[3]) - 1, int(f[4])
                nm = re.search(r"Name=([^;]+)", f[8])
                gid = re.search(r"ID=([^;]+)", f[8])
                name = nm.group(1) if nm else (gid.group(1) if gid else "")
                fam = re.sub(r"^ZYMTRI_2023_FAMILY_", "", name) if kind == "TE" else ""
                grp = ("passenger" if fam in PASSENGER else "pilot" if fam in PILOT else "other TEs") \
                    if kind == "TE" else "gene"
                m = per_chrom[f[0]][s:e]
                rows.append({"chrom": f[0], "start": s + 1, "end": e, "strand": f[6], "type": kind,
                             "feature": f[2], "name": name, "family": fam, "group": grp, "length": e - s,
                             "copy": f"{name}_{f[0]}_{s + 1}_{e}" if kind == "TE" else name,
                             "pct_unique_kmer": 100 * m.mean() if len(m) else np.nan})
        t = pd.DataFrame(rows)
        out = os.path.join(OUT, f"kmer_mappability_{gname}_k{KMER}.tsv")
        t.to_csv(out, sep="\t", index=False, float_format="%.4g")
        bed = os.path.join(OUT, f"features_{gname}.bed")              # for the read-based mappability (Euler)
        t.assign(s0=t.start - 1, score=0)[["chrom", "s0", "end", "copy", "score", "strand"]] \
            .to_csv(bed, sep="\t", index=False, header=False)
        print(f"Wrote {bed} (copy to Euler for CHIP_read_mappability.slurm)")
        print(t.groupby("group").pct_unique_kmer.describe().round(1).to_string())
        print(f"Wrote {out}")


if __name__ == "__main__":
    main()
