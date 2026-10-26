# Assembly pipeline (FINAL) — references for the experimental evolution

dry-run one sample first (`sbatch --array=0 …`).

## Assemblies
| sample | role | RagTag reference |
|---|---|---|
| 3D7_WT_parent, IPO323_WT_parent, IR0126B_WT_parent, IR0148B_WT_parent | WT ancestors = mapping references for each strain | ST99CH_3D7, IPO323 (no chr 18), IR01_26b, IR01_48b |
| IPO323_WT_18C_R3_sc, IPO323_dim2_18C_R2_sc | evolved single colonies with ChIP/RNA-seq | IPO323 (no chr 18) |

## Steps
| step | script | what | tools |
|---|---|---|---|
| 01 | `01_md5_check.sh` | check BMK archives against `data_md5.txt` (read only) | md5sum |
| 02 | `02_merge_reads.slurm.sh` | stream the CCS FASTQ of every SMRT cell out of the tar archives and pool them per sample; read-count parity check; read statistics | tar, gzip, seqkit |
| 03 | `03_hifiasm.slurm.sh` | de novo assembly, default parameters; primary contigs (`bp.p_ctg.gfa` → FASTA); then runs 03b | hifiasm 0.25.0 |
| 03b | `03b_flag_mito.sh` | flag mitochondrial contigs: one alignment to the IPO323 mt genome (asm5, MAPQ ≥ 30) covering ≥ 90 % of the contig at ≥ 90 % identity, contig ≤ 150 kb → renamed `mito_flagged_*` | minimap2, samtools |
| 04 | `04_ragtag.slurm.sh` | `ragtag.py scaffold <strain reference> <p_ctg.mitoflagged.fa> -u` (default parameters; unplaced contigs kept) | RagTag 2.1.0 |
| 05 | `05_keep_placed.sh` | keep chromosomes placed on reference chromosomes (+ `extra_chromosomes.tsv`: IR0126B chr 22); list removed contigs as mitochondrial (`mito_flagged_*`) or unplaced | seqkit, samtools |
| 06 | `06_compare_to_used.sh` | per-chromosome MD5 of rebuilt vs used assembly | python3 |
| stats | `FINAL/PART1/FINAL/00.assembly_stats.py` (Mac) | Supplementary table from the final assemblies + RagTag AGPs | python3 |

Inputs to fill in: `sample_archives.tsv` (sample → tar archive(s); the BMK `sampleName_clientId` tables give the
client IDs of the `*_clean.tar` files). Run: `bash run_all.sh` (01 + 02→03→04→05/06 with dependencies; 07 independent).

## NOTES
- IR0126B chr 22 was blasted to Zt10 assembly, and matches scaffold 15, and added to this assembly as chr 22 from `extra_chromosomes.tsv` (contig `ptg000017l`).
- IPO323 +dim2 18C R2 SC1: chr 11 sequence not placed as a separate scaffold (contig ptg000008l joined to chr 2).
