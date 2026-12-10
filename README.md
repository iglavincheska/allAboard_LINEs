# Full analysis pipeline

Everything needed to rebuild Figures 1–5, Supplementary Figures 1–14 and
Supplementary Tables 2–10 of the paper, from the point where the
sequencing data have already been processed on the HPC cluster.

The full pipeline is runnable as a pipeline for the HPC and local analysis
separately. Figures are plotted from source data by single scripts associated
with their cited number in the paper. Only the TrEMOLO analysis is done separately
and the modified fork is available at (https://github.com/iglavincheska/TrEMOLO), 
and is shipped with the Zenodo archive as input data (10.5281/zenodo.24835460).

The pipeline with all input data is available at 10.5281/zenodo.24835460.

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
`PART5` MFS1, and the rest of the analysis part for PART5 is done 
within the figure scripts.


## Analysis steps

Below is a list of the main steps in analysis and important thresholds/filters used,
but is not exhaustive.

### PART1 — Parent genomes: structural variants, TE insertions, methylation, SNPs
- Call pbsv structural variants on the PacBio HiFi assemblies (parental and evolved) against the WT-parent assembly (`TE_00`, `TE_01`).
- Keep TE-sized INS/DEL/DUP events (200–20,000 bp), annotate each by aligning the SV sequence to the TE consensus library with minimap2 (`asm20`, best hit) at ≥70% identity and ≥80% query coverage, and merge with TrEMOLO calls (`te_merge_pipeline`).
- Quantify 5mC methylation per CpG and per TE copy in the parents, split by Dim2 status (active vs inactive) (`5mC_01/02/03`).
- Measure post-evolution 5mC and build the evolved-lines table (`EV_01/02`).
- Compute the per-sample SNP sequence-context / trinucleotide spectrum (`SNP_01`).
- Fit ancestor growth curves (`PHENO_00`).

### PART2 — TE/LINE families, mappability, expression
- Group insertions into TE families and resolve the focal LINE family (engine copies, strain and expressed-copy alignments, group MSA and robustness) (`LINE_00–07`).
- Build a k-mer mappability track (`MAP_01`).
- Run DESeq2 differential expression, TE expression, TPM and QC/PCA (`RNA_01–05`), plus TEcount/TEtranscripts family-level TE expression (`RNA_07`).

### PART3 — ChIP chromatin and insertion–chromatin association
- ChIP preprocessing: PAF alignment, read mappability, matched control TEs and lifted copies (`CHIP_00a–d`).
- Genome-normalize ChIP signal and profile TE-body and flanking chromatin (`CHIP_01/04/06/10/12`), with post-evolution correlation (`CHIP_03`).
- Test insertion–chromatin-state association by permutation with regioneR (`INS_01`).

### PART4 — Gene effects, motifs, phenotype
- Identify genes near insertions and compare matched gene effects (`CHIP_11`, `GENE_01/02`).
- Scan consensus motifs and test enrichment with MEME/SEA (`MOTIF_01/02`).
- Build phenotype tables and the ancestor Dim2 effect (`PHENO_01/02`), and run post-evolution DESeq2 (`RNA_06`).

### PART5 — MFS1 and worldwide population (Fig 5, Suppl. Fig 12)
- BLAST the MFS1 fungicide-target amplicons against the MFS1 reference (e-value 1e-3) and the TE library (e-value 10), oriented to the reference (`MFS1_01`).
- Place insertions in the global panel (~1,570 assigned isolates): TE presence/absence joined to population-cluster assignment, for Fig 5a–d and Suppl. Fig 12.

Figures and supplementary tables are assembled from these outputs via the `figures` and `tables` Snakemake targets.


## What the workflow builds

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
  expressed copies.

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
