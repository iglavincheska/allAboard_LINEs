#!/usr/bin/env python3
"""
summary_table.py <WORK> <samples.tsv> <strains.tsv>
Supplementary tables for the Methods, from the pipeline outputs (missing files -> NA, so it can run on a partial run).
  <WORK>/summary/pacbio_samples.tsv   one row per sample:
      sequencing     SMRT cells, HiFi reads, yield, mean read length, read N50, median read QV, % reads >= Q20,
                     % reads with 5mC (MM/ML) tags
      decontam.      % reads removed, % assigned to the contaminant (IR0126B dim2 populations only)
      mapping        reads mapped / reads input (pbmm2 writes only mapped reads, so flagstat alone gives 100 %),
                     mean nuclear depth, % of the nuclear genome covered, % reads on the mt decoy
      SNP alignments reads removed by each filter (MAPQ, split, clipped, diverged), % kept, mean nuclear depth
      5mC            CpGs scored (nuclear), mean 5mC
      SNPs           parent used as "normal", Mutect2 PASS SNVs, final new SNPs vs parent = shared + line-specific,
                     line-specific with parental alt reads, % C>T/G>A
      SVs            novel SVs (pbsv) by type
  <WORK>/summary/pacbio_strains.tsv   one row per strain: reference, nuclear length, samples, unique final SNP sites,
                                      PASS SVs, excluded regions
  <WORK>/summary/methods_numbers.txt  median (range) of the numeric columns, overall and per sample type
"""
import sys, os, gzip, csv, statistics as st

W, SAMPLES, STRAINS = sys.argv[1:4]
OUT = os.path.join(W, "summary"); os.makedirs(OUT, exist_ok=True)
GL = {"IPO323": "+dim2", "3D7": "+dim2", "IR0126B": "Δdim2", "IR0148B": "Δdim2"}                # dim2 line label
D2 = {"IPO323": "-dim2", "3D7": "-dim2", "IR0126B": "+dim2", "IR0148B": "+dim2"}                # Dim2 status of WT
FLIP = {"+dim2": "-dim2", "-dim2": "+dim2"}


def tsv_row(path):                       # header + one value line -> dict
    try:
        r = list(csv.reader(open(path), delimiter="\t"))
        return dict(zip(r[0], r[1]))
    except (OSError, IndexError):
        return {}


def tsv_dict(path, key):                 # tsv -> {row[key]: row}
    try:
        return {r[key]: r for r in csv.DictReader(open(path), delimiter="\t")}
    except OSError:
        return {}


def primary_mapped(path):
    try:
        for line in open(path):
            if "primary mapped (" in line:
                return int(line.split()[0])
        for line in open(path):
            if " mapped (" in line:
                return int(line.split()[0])
    except OSError:
        pass
    return None


def coverage(path):                      # samtools coverage -> nuclear mean depth, breadth (%), % reads on mt
    try:
        rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]
    except OSError:
        return None, None, None
    nuc = [r for r in rows if r[0] != "mt"]
    L = sum(int(r[2]) for r in nuc)
    if not L:
        return None, None, None
    reads = sum(int(r[3]) for r in rows); mt = sum(int(r[3]) for r in rows if r[0] == "mt")
    return (round(sum(float(r[6]) * int(r[2]) for r in nuc) / L, 1), round(100 * sum(int(r[4]) for r in nuc) / L, 2),
            round(100 * mt / max(reads, 1), 2))


def cpg(path):                           # pb-CpG-tools combined BED -> nuclear CpGs scored, mean 5mC (%)
    if not os.path.exists(path):
        return None, None
    i_score, n, tot = 3, 0, 0.0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                h = line.lstrip("#").split()
                if "mod_score" in h:
                    i_score = h.index("mod_score")
                continue
            f = line.split("\t")
            if f[0] != "mt":
                n += 1; tot += float(f[i_score])
    return n, (round(tot / n, 2) if n else None)


def nvcf(path):
    try:
        with gzip.open(path, "rt") as fh:
            return sum(1 for l in fh if not l.startswith("#"))
    except OSError:
        return None


def pct(a, b):
    return round(100 * a / b, 2) if a is not None and b else None


def stype(sid, gt, par):
    if par == "True":
        return "WT ancestor" if gt == "WT" else "dim2 parent"
    return "single colony" if "_SC" in sid else "population"


strains = [l.rstrip("\n").split("\t") for l in open(STRAINS) if l.strip() and not l.startswith("#")]
samples = [l.rstrip("\n").split("\t") for l in open(SAMPLES) if l.strip() and not l.startswith("#")]
parent_of = {(r[1], r[2]): r[0] for r in samples if r[3] == "True"}

final = {}                               # strain -> list of final SNP rows
for s, _ in strains:
    try:
        final[s] = list(csv.DictReader(open(f"{W}/04_SNPs/compare/{s}/final_snps.tsv"), delimiter="\t"))
    except OSError:
        final[s] = None
nsv = {s: tsv_dict(f"{W}/05_SVs/novel/{s}/novel_sv_counts.tsv", "sample") for s, _ in strains}

rows = []
for sid, strain, gt, par, *_ in samples:
    R = {"strain": strain, "genotype": "WT" if gt == "WT" else GL.get(strain, gt),
         "dim2_status": D2[strain] if gt == "WT" else FLIP[D2[strain]], "type": stype(sid, gt, par), "sample": sid}
    # sequencing
    rq = tsv_row(f"{W}/01_ccs/{sid}.read_qc.tsv"); cs = tsv_row(f"{W}/01_ccs/{sid}.ccs.stats.tsv")
    y = rq.get("yield_bp")
    R.update({"SMRT_cells": cs.get("smrt_cells"), "HiFi_reads": rq.get("hifi_reads"),
              "yield_Gb": round(int(y) / 1e9, 2) if y else None, "mean_read_length": rq.get("mean_read_length"),
              "read_N50": rq.get("read_N50"), "median_read_QV": rq.get("median_read_QV"),
              "pct_reads_QV20": rq.get("pct_reads_QV20"), "pct_reads_5mC_tags": rq.get("pct_reads_5mC_tags")})
    # decontamination
    dc = tsv_row(f"{W}/01_ccs/{sid}.decontam.tsv"); hifi = int(rq["hifi_reads"]) if rq.get("hifi_reads") else None
    R["pct_reads_removed_decontam"] = round(100 - pct(int(dc["reads_kept"]), hifi), 2) if dc and hifi else "not cleaned"
    R["pct_contaminant_reads"] = dc.get("pct_contaminant", "not cleaned") if dc else "not cleaned"
    # mapping (input = decontaminated reads where cleaned)
    n_in = int(dc["reads_kept"]) if dc else hifi
    pm = primary_mapped(f"{W}/02_align/{sid}.flagstat.txt")
    dep, br, mt = coverage(f"{W}/02_align/{sid}.coverage.tsv")
    R.update({"reads_input_mapping": n_in, "reads_mapped": pm, "pct_mapped": pct(pm, n_in), "mean_depth_nuclear": dep,
              "pct_genome_covered": br, "pct_reads_mt": mt})
    # SNP-calling alignments (step 03b)
    sb = tsv_dict(f"{W}/02_align/{sid}.snp_bam_stats.tsv", "category")
    for k in ("low_mapq", "split", "clipped", "diverged", "kept"):
        R[f"snpbam_pct_{k}"] = sb[k]["pct_of_primary_mapped"] if k in sb else None
    R["snpbam_mean_depth_nuclear"] = coverage(f"{W}/02_align/{sid}.snp.coverage.tsv")[0]
    # 5mC
    R["CpGs_scored"], R["mean_5mC_pct"] = cpg(f"{W}/03_5mC/{sid}.cpg.combined.bed.gz")
    # SNPs
    if par == "True":
        for k in ("parent_normal", "mutect2_PASS_SNVs", "new_SNPs_vs_parent", "SNPs_shared", "SNPs_line_specific",
                  "SNPs_line_specific_parent_alt", "pct_CT_GA_all", "pct_CT_GA_line_specific"):
            R[k] = "parent"
    else:
        R["parent_normal"] = parent_of.get((strain, gt))
        R["mutect2_PASS_SNVs"] = nvcf(f"{W}/04_SNPs/mutect2/{sid}.PASS.snvs.vcf.gz")
        f = final[strain]
        if f is None:
            for k in ("new_SNPs_vs_parent", "SNPs_shared", "SNPs_line_specific", "SNPs_line_specific_parent_alt",
                      "pct_CT_GA_all", "pct_CT_GA_line_specific"):
                R[k] = None
        else:
            d = [r for r in f if r["sample"] == sid]; ls = [r for r in d if r["sharing"] == "line_specific"]
            R.update({"new_SNPs_vs_parent": len(d), "SNPs_shared": len(d) - len(ls), "SNPs_line_specific": len(ls),
                      "SNPs_line_specific_parent_alt": sum(int(r["parent_alt_reads"]) > 0 for r in ls),
                      "pct_CT_GA_all": round(100 * sum(r["CT_GA"] == "1" for r in d) / len(d), 1) if d else None,
                      "pct_CT_GA_line_specific": round(100 * sum(r["CT_GA"] == "1" for r in ls) / len(ls), 1) if ls else None})
    # SVs
    sv = nsv[strain].get(sid, {})
    for k, c in (("novel_SVs", "n"), ("novel_INS", "INS"), ("novel_DEL", "DEL"), ("novel_DUP", "DUP"),
                 ("novel_INV", "INV"), ("novel_other_SV", "other")):
        R[k] = "parent" if par == "True" else sv.get(c)
    rows.append(R)

cols = list(rows[0])
with open(f"{OUT}/pacbio_samples.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for R in rows:
        fh.write("\t".join("NA" if R[c] is None or R[c] == "" else str(R[c]) for c in cols) + "\n")

with open(f"{OUT}/pacbio_strains.tsv", "w") as fh:
    fh.write("strain\treference_WT_ancestor\tnuclear_length_bp\tsamples\tfinal_SNP_sites_unique\tPASS_SVs_joint\texcluded_regions\n")
    for s, asm in strains:
        try:
            L = sum(int(l.split("\t")[1]) for l in open(f"{W}/refs/{s}.WT_ancestor.mt.fa.fai") if l.split("\t")[0] != "mt")
        except OSError:
            L = None
        try:
            ex = ";".join(f"{l.split()[0]}:{int(l.split()[1]) + 1}-{l.split()[2]}" for l in open(f"{W}/refs/{s}.exclude.bed"))
        except OSError:
            ex = None
        u = len({(r["genotype"], r["chrom"], r["pos"], r["alt"]) for r in final[s]}) if final[s] is not None else None
        fh.write("\t".join("NA" if x is None else str(x) for x in
                           [s, os.path.basename(asm), L, sum(r[1] == s for r in samples), u,
                            nvcf(f"{W}/05_SVs/{s}.joint.pbsv.PASS.vcf.gz"), ex]) + "\n")


def rng(vals):
    v = []
    for x in vals:
        try:
            v.append(float(x))
        except (TypeError, ValueError):
            pass
    return f"median {st.median(v):g} (range {min(v):g}-{max(v):g}; n = {len(v)})" if v else "NA"


num = [c for c in cols if c not in ("strain", "genotype", "dim2_status", "type", "sample", "parent_normal")]
with open(f"{OUT}/methods_numbers.txt", "w") as fh:
    for c in num:
        fh.write(f"{c}: all {rng([R[c] for R in rows])}\n")
        for t in ("WT ancestor", "dim2 parent", "population", "single colony"):
            fh.write(f"    {t}: {rng([R[c] for R in rows if R['type'] == t])}\n")
print(open(f"{OUT}/methods_numbers.txt").read())
print(f"wrote {OUT}/pacbio_samples.tsv, pacbio_strains.tsv, methods_numbers.txt")
