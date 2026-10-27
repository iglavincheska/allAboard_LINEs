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

| step | script | what | output (`${OUT}`) |
|---|---|---|---|
| 00 | `00_config.sh`, `00_install.sh` (login node) | Configure Euler paths, modules, references, read layout, strandedness, and conda environments; check or install TElocal, TEtranscripts/TEcount, and R/DESeq2. | software environments; `${OUT}/telocal_version.txt`, `${OUT}/tetranscripts_version.txt` |
| 01 | `01_copy_raw.sh` (array: samples) | Copy the read-only BMK FASTQs to scratch under the sample names in `samples.tsv`; verify every file against the BMK MD5 report. | `0_raw/<sample>_R1.fq.gz`, `0_raw/<sample>_R2.fq.gz`, `0_raw/copy_md5_check.tsv` |
| 02 | `02_prepare_refs.sh` (references) | Validate FASTA and annotation contig names; create the stranded TE GTF and TElocal index; extract the exon GTF; build the STAR index. | `0_ref/<ref>/STAR/`, `<ref>.genes.exons.gtf`, `<ref>.TE.stranded.locInd{,.gtf}` |
| 03 | `03_trim.sh` (array: samples) | Trim adapters and low-quality bases from paired-end reads with Trimmomatic. | `1_trimmomatic/<sample>_R{1,2}_{P,U}.fq.gz`, `.trimmomatic.log` |
| 03b | `03b_fastqc.sh` (array: samples) | Run FastQC on both raw and trimmed reads. | `qc/fastqc_raw/`, `qc/fastqc_trimmed/` |
| 04 | `04_star.sh` (array: samples) | Two-pass, splice-aware STAR mapping to the selected reference. The unsorted BAM is TElocal input; the coordinate-sorted BAM supports QC and inspection. | `2_STAR/<ref>/<sample>.Aligned.unsorted.bam`, `.Aligned.sortedByCoord.bam{,.bai}`, `ReadsPerGene.out.tab`, `Log.final.out` |
| 05 | `05_strand_check.sh` (login node) | Optional early check of reverse-stranded library orientation from STAR gene counts. Run after STAR. | `strand_check.tsv` |
| 06 | `06_telocal.sh` (array: samples) | Count genes and TE copies with TElocal in multi mode, using the configured strandedness and EM iterations. | `3_TElocal/<ref>/<sample>.cntTable` |
| 06b | `06b_tecount.sh` (array: samples) | Count TE families with TEcount using the same BAM and gene annotation. | `4_TEcount/<ref>/<sample>.cntTable` |
| 06c | `06c_featurecounts.sh` (array: samples) | Produce unique and all-alignment TE copy counts using stranded, paired-end filters. | `5_featureCounts/<ref>/<sample>.{unique,all}.txt` |
| 07 | `07_qc_report.sh` | Combine BMK, trimming, STAR, strandedness, TElocal, FastQC, and MultiQC metrics. | `qc/qc_summary.tsv`, `qc/qc_ranges.tsv`, `qc/strand_check.tsv`, `qc/multiqc/multiqc_report.html` |
| 08 | `08_te_profile.sh` (optional array: samples) | Generate sense/antisense, unique-only and 1/NH-weighted coverage profiles for a TE family. Not submitted by `run_all.sh`. | `6_profiles/<ref>/<family>/<sample>.tsv` |
| 09 | `09_sample_qc.sh` | Calculate sample distances, PCA, and replicate correlations after TElocal. | `qc/sample_qc/` |
| 10 | `10_archive.sh` (optional) | Create an MD5-verified archive of scripts, reference inputs, reports, count tables, logs, and BAMs; exclude raw FASTQs and STAR indexes. | configured shared-work archive destination |

### Useful run modes

- `bash $SCRIPTS/run_all.sh --dry-run` — report completed and pending work without installing environments or submitting jobs.
- `bash $SCRIPTS/run_all.sh --qc-only` — run only missing FastQC tasks and the QC report; R/DESeq2 is checked through `00_install.sh --r-only`.
- `bash $SCRIPTS/run_all.sh --force` — submit even if RNA-seq jobs are already queued or running.
- `sbatch --array=1-N ... 08_te_profile.sh` — run the optional TE-family coverage profile separately.

## Save the results before scratch is purged (Mac terminal)
    # or simply: bash /Users/iglavinchesk/WP2/FINAL/fetch_pacbio_rna_v2.sh rna
    S=iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/06_RNAseq/pipeline_v2
    D=/Users/iglavinchesk/WP2/data/05_RNAseq/FINAL
    mkdir -p $D
    rsync -av $S/3_TElocal $S/4_TEcount $S/5_featureCounts $S/6_profiles $S/qc $S/strand_check.tsv $S/0_raw/copy_md5_check.tsv $S/*version*.txt $D/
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
