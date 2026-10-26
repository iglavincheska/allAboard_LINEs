# HPC pipelines (ETH Euler, SLURM)

Scripts as run on Euler, collected 2026-10-26. Each `HPC/` folder has its own README.md (steps, tools, outputs);
paths in the configs are the Euler paths used. Outputs, logs and data are not included.

| folder | pipeline | entry point | source |
|---|---|---|---|
| `0_newAssemblies/HPC` | hifiasm 0.25.0 -> mito flagging -> RagTag 2.1.0 -> placed chromosomes, compleasm | `run_all.sh` | Mac /Users/iglavinchesk/WP2/3_PacBio/1_scripts/assembly_pipeline/FINAL |
| `1_RNAseq/HPC` | Trimmomatic -> STAR 2-pass -> TElocal / TEcount / featureCounts, QC | `run_all.sh` | Euler /cluster/scratch/iglavinchesk/06_RNAseq/1_scripts |
| `2_PacBio/HPC` | pbmm2 -> 5mC (pb-CpG-tools), SNPs, SVs (pbsv), summary tables | `run_all.sh`, then `run_snp_compare.sh` | Euler /cluster/scratch/iglavinchesk/PacBio_pipeline_v2 |
| `3_ChIPseq/HPC` | Trimmomatic -> bowtie2 -> dedup -> bigwigs (log2 ChIP/input, pseudocount 0.05), MACS2, DiffBind (input offsets) | `run_all.sh` | Euler /cluster/scratch/iglavinchesk/9_ChIPseq_pipeline_v2/1_scripts |

## 2_PacBio: which steps give the final results
- 5mC: step 04. SVs: steps 07, 08. Read / mapping QC and the Methods tables: 02, 02b, 03, 09.
- **SNPs (final): 03b (SNP-calling alignments) -> 05d (Mutect2, evolved vs parent of the same genotype, FilterMutectCalls)
  -> 06b (read counts, bcftools mpileup) -> 06h (Mutect2 PASS + read-count criteria -> `compare/<strain>/final_snps.tsv`)**;
  06f (read check) and 05c/06g (HaplotypeCaller ploidy 10) are robustness checks. Chain: `run_snp_compare.sh`.
- 05 (HaplotypeCaller ploidy 1), 06 (joint genotyping) and 05b (Clair3) are still run by `run_all.sh` because 06b checks
  for their output, but their calls are not used for the final SNP numbers (compared in the SI only).
- `not_used/`: ClairS (00_install_clairs.sh, 06e), allele-frequency validation (06c, af_validation.py) and window depth
  (06d) - tried and dropped.

## 3_ChIPseq
- `not_used/`: one-off helper that set the log2-ratio pseudocount to 0.05 and resubmitted 07/09/10 (rerun_*.sh).
