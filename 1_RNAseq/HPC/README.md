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
