# ChIP-seq pipeline v2 (Euler)

BMK fastq (copied to scratch, md5) -> Trimmomatic -> bowtie2 (default best-alignment search, concordant pairs)
-> Picard dedup -> two BAM sets from the same alignment:
   unique  both mates MAPQ >= 30   : peaks (MACS2), DiffBind, genes / insertion flanks
   all     every mapped pair       : TE-family / TE-body coverage (multimappers at one random best locus)
-> RPGC + log2(ChIP/input) bigwigs (both sets) -> MACS2 -> consensus / union peak sets -> DiffBind (input offsets) -> QC
Two mapping modes: 2wtParent (all lines on the IPO323 WT ancestor) and 2own (each line on its own assembly).

Raw data (read only): /cluster/work/gdc/shared/p958/9_postEvol_chipseq/0_raw_data/BMK_DATA_20260521145910_1/Data
Everything else:      /cluster/scratch/iglavinchesk/09_ChIPseq  (1_scripts, 0_ref_inputs, pipeline_v2)

## Setup (Mac)
    ssh iglavinchesk@euler.ethz.ch "mkdir -p /cluster/scratch/iglavinchesk/09_ChIPseq/1_scripts /cluster/scratch/iglavinchesk/09_ChIPseq/0_ref_inputs"
    rsync -av --exclude _to_delete --exclude _old_version_20261020 /Users/iglavinchesk/WP2/9_ChIPseq_pipeline_v2/ \
      iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/09_ChIPseq/1_scripts/
    rsync -av /Users/iglavinchesk/WP2/data/09_PacBio/parent_assemblies/IPO323_WT_parent.clean.fasta \
      /Users/iglavinchesk/WP2/data/09_PacBio/parent_assemblies/IPO323_dim2_parent.clean.fasta \
      /Users/iglavinchesk/WP2/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_18C_R3_sc.renamed.clean.fa \
      /Users/iglavinchesk/WP2/data/00_genomes/post_evol_assemblies/ragtag/IPO323_dim2_18C_R2_sc.renamed.clean.fa \
      iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/09_ChIPseq/0_ref_inputs/

## Run (Euler, login node)
    export SCRIPTS=/cluster/scratch/iglavinchesk/09_ChIPseq/1_scripts
    bash $SCRIPTS/run_all.sh --dry-run      # status per step
    bash $SCRIPTS/run_all.sh                # installs conda envs if missing, submits only what is missing
    bash $SCRIPTS/run_all.sh --qc-only      # only the QC step

## Outputs (pipeline_v2/)
0_raw/ 1_trim/                     renamed fastq copies + md5check; trimmed reads + Trimmomatic logs
<mode>/2_bam/                      <S>.raw.bam (all concordant pairs) + bowtie2 logs
<mode>/3_dedup/                    <S>.all.bam, <S>.unique.bam (+ .nsorted), metrics/ (Picard, flagstat, samtools stats)
<mode>/4_bigwig/                   <S>.{unique,all}.1x.bw, <S>.{unique,all}.log2ratio.bw, replicate means
<mode>/5_macs2/<mark>/<line>/      MACS2 peaks per replicate (unique BAMs)
<mode>/6_peaksets/                 consensus (>= 2/3 replicates); 2wtParent: DiffBind union sets
2wtParent/7_diffbind/              DiffBind results (offsets), QC pdf
qc/                                read_table.tsv (+ ranges), peak_overlap.tsv, <mode>/<mark>_{correlation,PCA,fingerprint}
tool_versions_chip_env.txt         MACS2 / deepTools / bedtools / samtools / DiffBind versions

## Save results before scratch is purged (Mac)
    S=iglavinchesk@euler.ethz.ch:/cluster/scratch/iglavinchesk/09_ChIPseq/pipeline_v2
    D=/Users/iglavinchesk/WP2/data/08_ChIPseq/pipeline_v2; mkdir -p $D
    rsync -av --include='*/' --include='*.bw' --include='*Peak' --include='*.bed' --include='*.xls' --include='*.csv' \
      --include='*.tsv' --include='*.txt' --include='*.log' --include='*.pdf' --include='*.rds' --exclude='*' $S/ $D/
    # BAMs only if needed locally (large)
