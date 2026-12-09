# Full analysis pipeline

Everything needed to rebuild Figures 1–5, Supplementary Figures 1–14 and
Supplementary Tables 2–10 of the paper, from the point where the
sequencing data have already been processed on the HPC cluster.

## Quick start

```bash
cd local
snakemake --use-conda --cores 8                  # everything
snakemake --use-conda --cores 8 figures          # Figures 1-5, Supp Figs 1-14
snakemake --use-conda --cores 8 tables           # Supp Tables 2-10
snakemake --use-conda --cores 8 extras           # the text-cited extras
snakemake --use-conda --cores 1 -n               # dry run, 99 jobs
```

The first run with `--use-conda` solves and builds eight environments from
`local/envs/*.yaml`; allow time and disk for that. `--cores` is the only
knob that matters — no rule needs a cluster.


## Layout

```
local/              the workflow
  Snakefile         all rules; `all` is figures + tables + extras
  config.yaml       paths and environment selection
  envs/*.yaml       the eight conda environments
  input_manifest.txt  every staged input, addressed part-relative
  PART1..PART5/     analysis scripts, in dependency order
  PART1/te_merge_pipeline/   the TE merge sub-workflow (its own Snakefile)
figures/            figure and table scripts, and their source data
input_data/         the HPC-processed inputs, as real files
reference/          what to regenerate towards (see Verification)
env/                the environment as it was when the paper was run
figure_source_data/ collected per-figure source data
build_full_pipeline.sh   how this directory was assembled
```

`PART1` → TE calls, SNPs, evolved lines, parent and evolved line 5mC. 
`PART2` → LINE insertions, sequence groups, RNA-seq. 
`PART3` → mappability, ChIP-seq, permutation tests. 
`PART4` → gene-level effects, motifs, phenotypes, MFS1.
`PART5` is a placeholder the workflow iterates, the analysis part for 
PART5 is done within the figure scripts.


## Inputs

`PART1` 
1) (full_pipeline/input_data/PART1/0_invitro_postevol/1_data/0_rawData/OGparents) 
- Raw phenotyping data for calculating K and r of parent lines. Datasets 
include other strains tested in preliminary analysis and other conditions. 
Only 18C, IPO323, ST99CH_3D7, IR01_26b and IR01_48b are used.
2) (full_pipeline/input_data/PART1/data/00_genomes) 
- New genome assemblies for the WT-parents and IPO323 evolved lines used in 
this study with Earl Grey TE annotations.
3) (full_pipeline/input_data/PART1/data/09_PacBio/FINAL/5mC) 
- Processed CpG 5mC bigWig files from HiFi reads for each parent and evolved line.
4) (full_pipeline/input_data/PART1/data/09_PacBio/FINAL/SVs/novel)
- SVs in each evolved line filtered for ones also present in the parent.
5) (full_pipeline/input_data/PART1/TrEMOLO)
- TrEMOLO results are computed previously through TrEMOLO fork pipeline 
(https://github.com/iglavincheska/TrEMOLO). TrEMOLO uses raw reads.

`PART2`
1) (full_pipeline/input_data/PART2/data/05_RNAseq/FINAL/3_TElocal)
- Gene and TE counts from RNAseq TElocal analysis per TE copy.
2) (full_pipeline/input_data/PART2/data/05_RNAseq/FINAL/3_TEcount)
- Gene and TE counts from RNAseq TEcount analysis on TE family level.
3) (full_pipeline/input_data/PART2/data/05_RNAseq/FINAL/5_featureCounts)
- Read counts for uniquelly aligned and all aligned reads.
4) (full_pipeline/input_data/PART2/TrEMOLO)
- Fasta sequences from TrEMOLO inserts
5) (full_pipeline/input_data/PART2/*.hmm)
- Protein domains for the LINE endonuclease and reverse transcriptase.

`PART3`
1) (full_pipeline/input_data/PART3/data/08_ChIPseq/FINAL/2own)
- Processed ChIPseq bigwigs (log2 (ChIP/input) and RPGC 1x normalization without input)
mapped to each own assembly. 
2) (full_pipeline/input_data/PART3/data/08_ChIPseq/FINAL/2wtParent)
- Same but reads mapped to the WT-IPO323 parent.

`PART4`
1) (full_pipeline/input_data/PART4/0_invitro_postevol)
- in vitro phenotyping of post-evolution lines with each parent in the same batch.
2) (full_pipeline/input_data/PART4/1_inplanta_postevol)
- Same for in planta phenotyping
3) (full_pipeline/input_data/PART4/2_ec50_postevol)
- Same for EC50

`PART5`
Data from part 5 comes from previously published papers, here we include a subset
and consensus fasta files to ensure the pipeline is self-contained and reproducible.
1) (full_pipeline/input_data/PART4/data/MFS1)
- Consensus fasta files from MFS1 amplicon sequencing from Neau et al. 2025
2) (full_pipeline/input_data/WWpopulation/allIsolatesAssigned.subset.tsv.gz)
- Subset of the columns from the TE population calling .vcf from Baril et al. 2024

```bash
sort figures/source_data/Fig5/amplicons_vs_mfs1ref.tsv > /tmp/a
sort <regenerated copy>                                > /tmp/b
diff /tmp/a /tmp/b
```

## What the workflow builds, and what it does not

Generated: Figures 1–5, Supplementary Figures 1–14, Supplementary
Tables 2–10, and each figure's source data under
`figures/source_data*/` collected into `figure_source_data/`.

Outputs that no figure or table reads but the text cites, built by the
`extras` target:

- `LINE_07_group_robustness` — robustness of the sequence grouping and
  its sensitivity to the cut height
- `figure_source_data/growth/` — the ancestor growth fits and the dim2
  effect (K, r, doubling time, t90, Ne), reported in the Supplementary
  Notes
- `figures/source_data_renumbered/F_STable4/F_STable4b_IPO323_expressed_copies.tsv`
  — per-copy expression of the IPO323 fam_1058/148/164/1222 copies.
  Cited in the Supplementary Notes for the bounds on the number of
  expressed copies; it is **not** a missing block of Supplementary
  Table 4, which reports the per-genome counts only.

## Environments

`local/envs/*.yaml` is the specification, selected by `named_envs: false`
in `config.yaml`:

| environment | used by |
|---|---|
| `py` | the python scripts of PART1–4, the figure and table scripts |
| `seq` | `LINE_01/03/04/05` — BLAST+, HMMER, MAFFT |
| `meme` | `MOTIF_01/02` — MEME suite, BLAST+ |
| `minimap2` | `CHIP_00a` |
| `deseq2` | `RNA_01/04/06/07` — DESeq2, ashr |
| `regioner` | `INS_01` — regioneR, GenomicRanges |
| `te_merge` | the TE merge sub-workflow |
| `r_wwpop` | Figure 5a–d and Supplementary Figure 12 — tidyverse and the rest of the R plotting stack |


