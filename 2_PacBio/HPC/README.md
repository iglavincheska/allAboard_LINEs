# Variant pipeline (FINAL) — SNPs, SVs and 5mC of the experimental-evolution lines

SLURM pipeline (same layout as `assembly_pipeline/FINAL`), rebuilt from `postevol_snakemake` and reduced to the three
outputs used in the paper. **Not run yet** (scripts syntax-checked; `novel_variants.py`, `read_qc.py`, `summary_table.py` tested on mock data).

Every sample of a strain (WT ancestor, dim2 parent, 18 °C evolved populations and single colonies; `samples.tsv`,
36 samples = parents + 18 °C archives of the 4 strains used previously (4 contaminated archives excluded, see `excluded_samples.tsv`) in `p958/6_postEvol_PacBio_analyses/1_postevol_analyses/0_raw_data` (sample id = archive name without `_clean.tar`); no 28 °C, no ISY92) is mapped to the **WT-ancestor assembly** of the strain (`strains.tsv`).

| step | script | what | output (`$WORK` = `/cluster/scratch/iglavinchesk/PacBio_pipeline_v2/results`) |
|---|---|---|---|
| 00 | `00_make_archive_table.sh` (login node) | draft `sample_archives.tsv`: all `*_clean.tar` under RAW_ROOT; `<sample>_clean.tar` assigned automatically, the rest listed in `sample_archives.unmatched.txt` for manual assignment (BMK sampleName_clientId tables) | `sample_archives.tsv` |
| 01 | `01_reference.slurm.sh` (array: 4 strains) | copy WT-ancestor assembly; stop if a chromosome is > 50 % N; append IPO323 mt as decoy `mt`; faidx, GATK dict, pbmm2 index; exclusion BED = `mt` + `exclude_regions/<strain>.bed` | `refs/` |
| 02 | `02_ccs_bam.slurm.sh` (40 samples) | for every archive of the sample (`sample_archives.tsv`): copy to scratch, md5 check against `data_md5.renamed.txt`, extract `*.ccs.bam`, delete the copy; concatenate all SMRT cells; read-count and MM-tag checks; **read QC** (`scripts/read_qc.py`: reads, yield, mean/N50 length, read QV from `rq`, % ≥ Q20/Q30, % reads with 5mC tags) | `01_ccs/<s>.ccs.bam`, `.ccs.stats.tsv`, `.read_qc.tsv` |
| 02b | `02b_decontam.slurm.sh` | **IR0126B −dim2 parent + T27 populations only** (not single colonies; `DECONTAM_GROUPS`, `DECONTAM_SKIP`; not submitted for other samples): stringent competitive mapping against own WT ancestor vs IPO323 WT ancestor (`scripts/decontam_assign.py`): penalty = NM + clipped bases; keep only reads with target MAPQ ≥ 20 and IPO323 penalty ≥ 10 higher (or no contaminant hit); contaminant, ambiguous, low-MAPQ, unaligned reads removed; CCS BAM subset by name (5mC tags kept) | `01_ccs/<s>.final.bam`, `.decontam.tsv`, `.decontam_hist.tsv` (check: bimodal, trough around the margin), `.decontam_reads.tsv.gz` |
| 03 | `03_align.slurm.sh` | `pbmm2 align --preset HIFI --sort`; read group ID = SM = sample; **mapping QC** (flagstat; `samtools coverage`: depth, breadth, reads on mt decoy) | `02_align/<s>.bam`, `.flagstat.txt`, `.coverage.tsv` |
| 04 | `04_5mC.slurm.sh` | `aligned_bam_to_cpg_scores --modsites-mode reference --pileup-mode model` | **`03_5mC/<s>.cpg.combined.bw`**, `.bed.gz` |
| 05 | `05_haplotypecaller.slurm.sh` | HaplotypeCaller, gVCF, ploidy 1 | `04_SNPs/gvcf/` |
| 06 | `06_joint_snps.slurm.sh` (4 strains) | joint genotyping per strain; SNPs; hard filters QD<2, QUAL<30, FS>60, SOR>3, MQ<40, MQRankSum<−12.5, ReadPosRankSum<−8; genotypes GQ<20, DP<15 or DP > 2.5× the sample's mean depth → missing; exclusion BED; novel SNPs | **`04_SNPs/<strain>.snps.PASS.vcf.gz`**, **`04_SNPs/novel/<strain>/<s>.novel_snps.bed`** |
| 05b | `05b_clair3.slurm.sh` | second SNP caller: Clair3 (HiFi model, `--haploid_precise`) per sample (used for single colonies and parents) | `04_SNPs/clair3/<s>/merge_output.vcf.gz` |
| 06b | `06b_snp_af_compare.slurm.sh` (4 strains) | `bcftools mpileup` read counts (MAPQ ≥ 20, BQ ≥ 20, alt reads on both strands) for all samples jointly; new SNPs by allele frequency (populations AF ≥ 0.10, single colonies AF ≥ 0.80; ≥ 4 alt reads, depth 15 – 2.5× mean; parent ≥ 15 reads, 0 alt), by Clair3 (single colonies) and GATK; single-colony consensus = ≥ 2 callers (Clair3 calls also need AF ≥ 0.7 and the depth window); sharing classes private / within_replicate / multi_replicate (per line = private + within_replicate), C>T/G>A and in_TE per call (`annot/<strain>_WT.TEs.bed`); caller agreement and false positives of the ancestors vs their own assembly (`scripts/snp_callers.py`) | **`04_SNPs/novel_callers/<strain>/<s>.final.bed`**, `<s>.{AF,clair3,consensus}.bed`, `caller_comparison.tsv`, **`novel_snp_classes.tsv`** |
| 07 | `07_pbsv_sample.slurm.sh` | `pbsv discover --hifi`; `pbsv call --hifi -m 50` per sample | `05_SVs/per_sample/<s>.pbsv.vcf.gz` (te_merge_pipeline) |
| 08 | `08_pbsv_joint.slurm.sh` (4 strains) | joint `pbsv call` per strain; PASS, no BND, ≥ 50 bp, exclusion BED; novel SVs | **`05_SVs/<strain>.joint.pbsv.PASS.vcf.gz`**, **`05_SVs/novel/<strain>/<s>.novel_svs.bed`** |
| 09 | `09_summary.slurm.sh` | Methods tables (`scripts/summary_table.py`; rerunnable, missing → NA) | **`summary/pacbio_samples.tsv`** (per sample: SMRT cells, HiFi reads, yield, mean length, read N50, median QV, % ≥ Q20, % 5mC-tagged reads, % mapped, nuclear depth, % genome covered, % reads on mt, CpGs scored, mean 5mC, novel SNPs/SVs by type), `summary/pacbio_strains.tsv`, `summary/methods_numbers.txt` (median/range per sample type for the text) |

Novel = relative to the parent of the same genotype (WT lines vs WT ancestor, dim2 lines vs dim2 parent (+dim2 in IPO323/3D7, -dim2 in IR0126B/IR0148B)):
SNP — ALT in the sample, parent called REF; SV — ALT in the sample, parent 0/0 with no ALT read and ≥ 5 reads.
`<parent>.parent_snps.bed`: ALT calls of the parents (WT ancestor on its own assembly: expect ~0 = sanity check).

Run: `bash run_all.sh -n` (dry run: shows what would be submitted), then `bash run_all.sh [--max N]`. It is
resume-safe: per step and sample it skips work whose last output file exists or that is still queued (squeue), submits
only the rest with dependencies, and reruns the joint steps (06/06b/08) for strains that got new per-sample output.
`--max N` limits each per-sample array to N tasks running at once; `--force` redoes everything not queued.
Single sample: `run_sample.sh`; joint steps of one strain: `run_joint.sh`.
Array sizes are taken from `samples.tsv`/`strains.tsv` by `run_all.sh`. Test first with one task (index = 0-based row of samples.tsv; 20 = IR0126B WT ancestor): `sbatch --array=0 01_reference.slurm.sh`, `sbatch --array=0 02_ccs_bam.slurm.sh`, …

## Before running
- Software: `bash 00_install_env.sh` (once, login node): checks the GDC modules (samtools 1.22.1, bcftools 1.22, GATK 4.6.1.0), creates conda envs `vp_pacbio` (pbmm2, pbsv, pb-cpg-tools) and `vp_clair3` (Clair3; set `CLAIR3_MODEL` = hifi (Sequel II) or hifi_revio) and writes `software_versions.txt` (versions for the Methods) + `vp_pacbio.yml`.
- `bash 00_make_archive_table.sh`; assign unmatched archives by hand (several lines per sample if it was sequenced on several cells/deliveries). `run_all.sh` refuses to start if a sample has no readable archive.
- Check `[CHECK]` paths: WT-ancestor assemblies (`strains.tsv`), `MITO_REF`, conda env with pbmm2/pbsv/pb-CpG-tools (`00_config.sh`).
- IR0126B: step 01 stops if chr22 is still mostly N — put the repaired assembly in place.
- Copy the folder to `/cluster/scratch/iglavinchesk/PacBio_pipeline_v2`.

## Changes vs `postevol_snakemake`
- SNPs: second caller (Clair3, haploid) and allele-frequency calls for populations (ploidy-1 GATK only sees majority alleles); maximum-depth filter (2.5× mean) for all callers.
- IR0126B decontamination (was a separate script, `remove_crossconta_26B.sh` v4, on FASTQ): now in the pipeline, on the CCS
  BAM (keeps 5mC tags), stringent: own WT ancestor as target (not IR01_26b), IPO323 WT ancestor as contaminant (not MG2),
  clipped bases penalised, margin 10 (v4: 0), ambiguous reads removed. IR0126B −dim2 parent and T27 populations only (not single colonies, not WT).
- Reference: WT-ancestor assembly (was IPO323-18chr-mt / 3D7 / IR0148B / Zt10).
- GQ/DP genotype filters applied (were only flagged in FORMAT/FT and ignored downstream).
- Mito: decoy `mt` contig + chimera exclusion (the mito read filter was never active).
- Novel SVs from joint genotyping (was: no parent SV of the same type within 50 bp).
- 5mC: `--modsites-mode reference` (was default `denovo`).
- Dropped: depth/accessory calls, TE classification, recurrent filters, summaries, Snakemake.
