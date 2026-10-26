# RNA-seq pipeline v2 (Euler)

BMK fastq copied to scratch under sample names (md5-checked) -> Trimmomatic -> STAR 2-pass (gene-GTF junctions)
-> TElocal (multi, stranded reverse, stranded TE index)

Raw data: /cluster/work/gdc/shared/p958/10_postEvol_RNAseq/BMK_DATA_20260928170146_1/Data  (read only)
Everything else: /cluster/scratch/iglavinchesk/10_postEvol_RNAseq  (scripts, references, outputs)

## Setup (Mac terminal)
    ssh iglavinchesk@euler.ethz.ch "mkdir -p /cluster/scratch/iglavinchesk/10_postEvol_RNAseq/SCRIPTS/pipeline_v2 /cluster/scratch/iglavinchesk/10_postEvol_RNAseq/0_ref_inputs"
    rsync -av /Users/iglavinchesk/WP2/10_RNAseq_pipeline_v2/ \
      iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/10_postEvol_RNAseq/SCRIPTS/pipeline_v2/
    rsync -av /Users/iglavinchesk/WP2/data/09_PacBio/parent_assemblies/{IPO323,IR0126B}_WT_parent.clean.fasta \
      /Users/iglavinchesk/WP2/data/01_annotations/new_parent_assemblies/{IPO323_WT_parent.renamed.clean.genesLifted.gtf,IPO323_WT_parent.renamed.clean.fasta.filteredRepeats.bed,IPO323_WT_parent.renamed.clean.filteredRepeats.gff,IR0126B_WT_parent.renamed.clean.genesLifted.gtf,IR0126B_WT_parent.renamed.clean.filteredRepeats.bed,IR0126B_WT_parent.renamed.clean.filteredRepeats.gff} \
      iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/10_postEvol_RNAseq/0_ref_inputs/

## Run (Euler)
1. Fill EDIT_ME in 00_config.sh (STAR/samtools modules, TElocal env, CONDA_SH).
2. `export SCRIPTS=/cluster/scratch/iglavinchesk/10_postEvol_RNAseq/SCRIPTS/pipeline_v2`
3. `bash $SCRIPTS/run_all.sh`  (01_copy_raw copies + md5-checks the 48 fastqs, then trimming/STAR/TElocal follow)
4. After STAR: `bash $SCRIPTS/05_strand_check.sh`

## Pipeline steps

`run_all.sh` is safe to rerun: it checks completion markers and required outputs, then submits only missing work with SLURM dependencies.

1. **Configure paths and software**
   Edit `00_config.sh` with the Euler paths, module names, reference table locations, read layout, strandedness, and conda environments. The merged `00_install.sh` checks or installs TElocal, TEtranscripts/TEcount, and R/DESeq2. Use `bash $SCRIPTS/run_all.sh --dry-run` to inspect the planned work without installing environments or submitting jobs.

2. **Copy and verify the raw reads — `01_copy_raw.sh`**
   Read-only BMK FASTQ files are copied into `${OUT}/0_raw/` under the sample names in `samples.tsv`. Each copy is checked against the BMK MD5 report, and `copy_md5_check.tsv` records the results.

3. **Prepare per-reference resources — `02_prepare_refs.sh`**
   For every reference in `refs.tsv`, the pipeline validates that FASTA and annotations use compatible contig names, creates the stranded TE GTF and TElocal index, extracts the gene exon GTF, and builds the STAR genome index in `${OUT}/0_ref/<ref>/`.

4. **Trim paired-end reads — `03_trim.sh`**
   Trimmomatic removes adapter sequence and low-quality bases from the copied reads. Paired and unpaired reads plus the trimming log are written to `${OUT}/1_trimmomatic/`.

5. **Run FastQC — `03b_fastqc.sh`**
   FastQC is run on the raw and trimmed reads. Reports are written under `${OUT}/qc/fastqc_raw/` and `${OUT}/qc/fastqc_trimmed/`.

6. **Map reads with STAR — `04_star.sh`**
   STAR performs two-pass spliced mapping against the selected reference. The unsorted BAM is used by TElocal; a coordinate-sorted BAM and index are retained for QC and downstream inspection. STAR logs and `ReadsPerGene.out.tab` are written under `${OUT}/2_STAR/<ref>/`.

7. **Check library strandedness — `05_strand_check.sh`**
   After STAR finishes, this optional login-node check summarizes the fraction of reads in the expected reverse-stranded orientation. It writes `${OUT}/strand_check.tsv`.

8. **Count genes and TE copies with TElocal — `06_telocal.sh`**
   TElocal uses the STAR unsorted BAM, the gene exon GTF, and the stranded TE locInd index. It runs in multi mode with the configured strandedness and EM iterations, producing `${OUT}/3_TElocal/<ref>/<sample>.cntTable`.

9. **Count TE families with TEcount — `06b_tecount.sh`**
   TEcount uses the same BAM and gene annotation but resolves multimappers at the TE-family level. Results are written to `${OUT}/4_TEcount/<ref>/`.

10. **Count TE copies with featureCounts — `06c_featurecounts.sh`**
    featureCounts produces unique and all-alignment copy-level counts, using the stranded TE annotation and paired-end filters. Results are written to `${OUT}/5_featureCounts/<ref>/`.

11. **Build the QC report — `07_qc_report.sh`**
    The report combines BMK read statistics, trimming, STAR, strandedness, TElocal, and FastQC/MultiQC information. It writes `qc_summary.tsv`, `qc_ranges.tsv`, `strand_check.tsv`, and `qc/multiqc/multiqc_report.html`.

12. **Generate an optional TE coverage profile — `08_te_profile.sh`**
    This step is not submitted by `run_all.sh`. Submit it manually for a TE family after STAR is complete:
    `sbatch --array=1-N --export=ALL,SCRIPTS=$SCRIPTS,FAMILY=ZYMTRI_2023_FAMILY_1058 -o $OUT/logs/%x_%A_%a.out $SCRIPTS/08_te_profile.sh`
    Profiles are written to `${OUT}/6_profiles/<ref>/<family>/`.

13. **Run sample-level QC — `09_sample_qc.sh`**
    After TElocal, this step calculates sample distances, PCA, and replicate correlations in `${OUT}/qc/sample_qc/`.

14. **Archive the completed run — `10_archive.sh`**
    This optional job creates a compressed, MD5-verified archive of scripts, reference inputs, reports, count tables, logs, and BAMs while excluding raw FASTQs and STAR indexes. It copies the archive to the configured shared-work destination.

### Useful run modes

- `bash $SCRIPTS/run_all.sh --dry-run` — report completed and pending work without installing environments or submitting jobs.
- `bash $SCRIPTS/run_all.sh --qc-only` — run only missing FastQC tasks and the QC report; R/DESeq2 is checked through `00_install.sh --r-only`.
- `bash $SCRIPTS/run_all.sh --force` — submit even if RNA-seq jobs are already queued or running.
- `sbatch --array=1-N ... 08_te_profile.sh` — run the optional TE-family coverage profile separately.

## Save the results before scratch is purged (Mac terminal)
    S=iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/10_postEvol_RNAseq/pipeline_v2
    D=/Users/iglavinchesk/WP2/data/05_RNAseq/04_TElocal_v2
    mkdir -p $D
    rsync -av $S/3_TElocal $S/strand_check.tsv $S/0_raw/copy_md5_check.tsv $D/
    rsync -av --include='*/' --include='*Log.final.out' --include='*ReadsPerGene.out.tab' --include='*flagstat.txt' --exclude='*' $S/2_STAR $D/
    rsync -av --include='*.log' --exclude='*.fq.gz' $S/1_trimmomatic $D/
    rsync -av $S/0_ref $D/ --exclude='STAR'     # stranded TE index + exon GTF actually used
    # BAMs (~0.8 GB each) only if you want them locally:
    # rsync -av --include='*/' --include='*sortedByCoord.bam*' --exclude='*' $S/2_STAR $D/

## Outputs (${OUT})
0_raw/              renamed copies of the BMK fastqs + copy_md5_check.tsv
0_ref/<ref>/        STAR index, exon GTF, stranded TE locInd
1_trimmomatic/      paired/unpaired trimmed reads + logs
2_STAR/<ref>/       unsorted BAM (TElocal input), coord-sorted BAM + bai, ReadsPerGene, Log.final.out
3_TElocal/<ref>/    <sample>.cntTable
strand_check.tsv
