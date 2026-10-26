# Assembly pipeline (FINAL) — references for the experimental evolution

Consolidated from the scripts in `3_PacBio/1_scripts/assembly_pipeline/` (01_untar_merge_fastq…, 02_hifiasm_assembly.sh,
03_cleanup_ragtag.sh, 02.1_run_qc_array.sh, compare_chromsizes.sh). It reproduces **what was used**, not a new
assembly effort: the final assemblies are the chromosomes placed by RagTag; everything else is dropped.

**Not run as a whole yet.** Every step is taken from a script that was run, but the consolidated version has not been
executed on Euler: dry-run one sample first (`sbatch --array=0 …`).

## Assemblies
| sample | role | RagTag reference |
|---|---|---|
| 3D7_WT_parent, IPO323_WT_parent, IR0126B_WT_parent, IR0148B_WT_parent | WT ancestors = mapping references for each strain | ST99CH_3D7, IPO323 (no chr 18), IR01_26b, IR01_48b |
| IPO323_WT_18C_R3_sc, IPO323_dim2_18C_R2_sc | single colonies with ChIP/RNA-seq | IPO323 (no chr 18) |

## Steps
| step | script | what | tools |
|---|---|---|---|
| 01 | `01_md5_check.sh` | check BMK archives against `data_md5.txt` (read only) | md5sum |
| 02 | `02_merge_reads.slurm.sh` | stream the CCS FASTQ of every SMRT cell out of the tar archives and pool them per sample; read-count parity check; read statistics | tar, gzip, seqkit |
| 03 | `03_hifiasm.slurm.sh` | de novo assembly, default parameters; primary contigs (`bp.p_ctg.gfa` → FASTA); then runs 03b | hifiasm 0.25.0 |
| 03b | `03b_flag_mito.sh` | flag mitochondrial contigs: one alignment to the IPO323 mt genome (asm5, MAPQ ≥ 30) covering ≥ 90 % of the contig at ≥ 90 % identity, contig ≤ 150 kb → renamed `mito_flagged_*` | minimap2, samtools |
| 04 | `04_ragtag.slurm.sh` | `ragtag.py scaffold <strain reference> <p_ctg.mitoflagged.fa> -u` (default parameters; unplaced contigs kept) | RagTag 2.1.0 |
| 05 | `05_keep_placed.sh` | keep chromosomes placed on reference chromosomes (+ `extra_chromosomes.tsv`: IR0126B chr 22); list removed contigs as mitochondrial (`mito_flagged_*`) or unplaced | seqkit, samtools |
| 05b | `05b_mito_in_chromosomes.sh` | mitochondrial sequence inside final chromosomes (mt genome aligned to the assembly, blocks > 1 kb) → BED of regions to exclude from variant calls | minimap2, bedtools |
| 06 | `06_compare_to_used.sh` | per-chromosome MD5 of rebuilt vs used assembly | python3 |
| 07 | `07_compleasm.slurm.sh` | gene-space completeness (BUSCO lineage pezizomycotina_odb10) | compleasm 0.2.7 |
| stats | `FINAL/PART1/FINAL/00.assembly_stats.py` (Mac) | Supplementary table from the final assemblies + RagTag AGPs | python3 |

Inputs to fill in: `sample_archives.tsv` (sample → tar archive(s); the BMK `sampleName_clientId` tables give the
client IDs of the `*_clean.tar` files). Run: `bash run_all.sh` (01 + 02→03→04→05/06 with dependencies; 07 independent).

## Differences from the historical runs (do not affect the final assemblies)
- Mitochondrial contigs: flagged before RagTag as in most historical runs (`mito_flagged_*`); one run (R3 SC2) instead
  scaffolded them onto an appended IPO323 mt sequence. The final assemblies contain placed chromosomes only, so this
  changes nothing in them.
- RagTag reference for IPO323 +dim2 parent was once the MG2 toplevel file; not part of this table.
- hifiasm threads 8 instead of 2 (output does not depend on the thread count).
- IR0126B chr 22 was added by hand; here it is added from `extra_chromosomes.tsv` (contig `ptg000017l`).

## Verified so far (2026-10-22)
The RagTag AGPs of all six assemblies (`data/00_genomes/assembly_agp/`) reproduce the chromosome lengths of the
`.clean` files exactly; for IPO323 WT 18C R3 SC2 all 20 chromosome MD5 sums are identical. Three AGPs
(R3 SC2, R2 SC1, IR0126B WT) were transcribed from pasted text — replace with the original files when available.

## Known issues (footnotes / exclusions)
- Mitochondrial sequence fused to chromosome starts (hifiasm chimeras): 3D7 WT chr 7:1–12,761; IPO323 WT 18C R3 SC2
  chr 6:1–69,321 → `FINAL/tables/00.assembly_mito_blocks.bed`; exclude from SNP/SV calls.
- IR0126B WT chr 22 in the Mac copy: 41,595 bp sequence + 592,742 N, stale `.fai` (says 41,595 bp) — check the copy used
  on Euler; if damaged, replace with `ptg000017l` from `ragtag.scaffold.fasta` (step 05 does this).
- IPO323 +dim2 18C R2 SC1: chr 11 sequence not placed as a separate scaffold (contig ptg000008l joined to chr 2).
