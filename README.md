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


**`figures/source_data/Fig5/amplicons_vs_mfs1ref.tsv`** and
**`mfs1_w2020_vs_ZymTri_2023.full.tsv`** (`local/PART4/MFS1_01_amplicon_blast.py`).
BLAST of the 83 per-isolate
amplicon consensuses against the MFS1 reference and against the TE
library. The two runs use different e-value cutoffs because they were
separate searches, and the amplicons are oriented to the reference
first — roughly half the consensus files are in the opposite
orientation, which is what mirrors the coordinates Figure 5e/f draws
from. The isolate labels are not recoverable from the file names
(`20-BLG17.fasta` holds `BG17_2022-02-06_IIB`), so that mapping is
recorded in `local/PART4/mfs1_isolate_ids.tsv`.

The amplicon consensuses themselves are **deposited separately and are not
redistributed here** — see *ACCESSION NOT SET* — so by default these two
tables arrive as supplied inputs rather than being rebuilt. To regenerate
them, put the consensus fastas in
`input_data/PART4/data/MFS1/2021_Elza/2_Consensus/`; rule `MFS1_01`
appears as soon as that directory holds `*.fasta`, and it runs the script
with the flags above. Comparing its output with the shipped tables is the
check that the derivation is faithful — compare row sets rather than bytes,
since the row order is sorted but the files were written at different times:

```bash
sort figures/source_data/Fig5/amplicons_vs_mfs1ref.tsv > /tmp/a
sort <regenerated copy>                                > /tmp/b
diff /tmp/a /tmp/b
```

**The pruned phenotyping inputs** (`local/PART4/PHENO_00_prune_inputs.py`).
The post-evolution plates also carried a fifth strain that appears in no
script here, the lines evolved at 28 °C, and the evolved lines of 3D7,
IR01_26b and IR01_48b, of which only the *ancestors* are used. Both
consumers discard all of these before any eAUC, ratio, test or
Benjamini-Hochberg correction, so removing them cannot change a result;
that was verified by running `PHENO_00`, `PHENO_01` and `PHENO_02`
before and after and diffing the output tables, which came out
identical. The bixafen and propiconazole plates are deliberately kept:
nothing reads them either, but they are the raw readings behind the EC50
column that is reported.


## What the workflow builds, and what it does not

Generated: Figures 1–5, Supplementary Figures 1–14, Supplementary
Tables 2–10, and each figure's source data under
`figures/source_data*/` collected into `figure_source_data/`.

Supplied, not generated: **Supplementary Table 1 and Tables 11–16** are
curated, so they sit in `reference/tables/` as the frozen versions.
Table 11 is the worldwide-population metadata, 12 the primers, 13 the
PacBio sequencing summary, 14 assembly QC, 15 RNA-seq and 16 ChIP-seq.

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


## Verification

`reference/` holds what a rerun should reproduce:

- `reference/figure_source_data/` — the per-figure source data of the
  published Zenodo figure archive
- `reference/tables/` — the sixteen frozen supplementary tables, plus
  `0_TableList.docx`

Compare regenerated tables with:

```bash
python3 ../_verify/compare_tables.py \
    --reference   reference/tables \
    --regenerated figures/output_renumbered
```

Two caveats that will otherwise look like failures. The frozen workbooks
were re-saved by hand, so their single sheet is named `Sheet1` and the
scripts' `legend` sheet is absent — only the first sheet's values are
comparable. And in Tables 7, 8 and 9 the `chrom:pos` column of the
frozen copies was coerced by Excel into durations, so column 1 of those
three has no usable reference; the comparison skips it and says so.

Supplementary Figure 12 is best checked on its source-data tables rather
than on the rendered PDF. All of its permutations are seeded
(`set.seed(SEED)`, 1000 permutations), so the tables are exactly
reproducible, but the typography is not — see below.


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

**These specify solvable environments, not pinned ones.** Only
`python=3.12` and `r-base=4.3` are constrained; everything else resolves
to whatever the channels offer. For most of the pipeline that is
immaterial, but `bioconductor-deseq2` with `r-ashr` (the shrunken log
fold changes behind Figure 4 and Tables 7–9) and `blast` (hit sets and
e-values behind Figure 5e/f and Table 5) can move results between
versions. The environments as solved for the published run were not
retained, so `env/` holds the as-run record of the machine instead:
`conda_list_*`, `conda_env_*` and the R `sessionInfo()`. Treat `env/` as
a description of one machine and `local/envs/` as the specification.

**Typography.** The R figure scripts use Arial when `systemfonts`
reports it and fall back to `sans` otherwise. Arial is proprietary and
no conda channel ships it, so figures built in `r_wwpop` are set in the
fallback face. The data and every source-data table are unaffected. To
reproduce the published typography, set `rscript` in `config.yaml` to the
absolute path of a system R that has Arial; left `null`, the rule uses
its environment's R.


## Licences

Code: *LICENCE NOT SET*

Data: *LICENCE NOT SET*

`input_data/WWpopulation/allIsolatesAssigned.subset.tsv.gz` is adapted
from a third-party dataset under CC BY 4.0; its attribution, DOI and the
list of changes are in `input_data/WWpopulation/README.txt`.

The MFS1 amplicon consensus sequences behind
`figures/source_data/Fig5/amplicons_vs_mfs1ref.tsv` are deposited
separately: *ACCESSION NOT SET*.
