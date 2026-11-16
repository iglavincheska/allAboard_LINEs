# TE merge pipeline

TE insertions (and TE losses) per PacBio HiFi sample from two callers, merged:

| step | rule | script | output (per sample) |
|---|---|---|---|
| 1 | `extract_vcf_candidates` | `01_extract_vcf_te_candidates.py` | pbsv PASS INS/DEL/DUP, 200–20,000 bp, as FASTA (`te_candidates.fasta/.tsv`) |
| 2 | `align_te_library`, `paf_to_bed` | minimap2 `-x asm20`, `02_paf_to_bed.py` | `vcf_te.bed`: SVs with a TE alignment of ≥ 70 % identity over ≥ 80 % of the SV sequence |
| 3 | `map_tremolo_families` | `03_map_tremolo_families.py` | `tremolo_te.bed`: TrEMOLO calls with TE family names |
| 4 | `merge_vcf_tremolo` | `04_merge_vcf_tremolo.py` | evolved samples: `merged_te.both / vcf_only / tremolo_only.tsv` (pbsv–TrEMOLO match within 10 bp) |
| 5 | `extract_joint_candidates`, `align_joint`, `joint_paf_to_bed` | steps 1–2 on the joint pbsv VCF (`--sites-only`) | per strain: `joint/<strain>/joint_te.bed`, TE annotation of every joint PASS INS/DEL/DUP site |

Parents go through steps 1–3 only (their calls are the parent filter downstream). Step 5 annotates the novel SVs
that have no record in the sample's own VCF (joint-only). This pipeline only annotates: every novelty, support
and frequency filter is applied in `../TE_00_inputs.py`.

Inputs: pbsv per-sample VCFs (PacBio pipeline v2, step 07), the joint pbsv VCFs (step 08), TrEMOLO results (`../run_tremolo.sh`), the WT-parent
assemblies (DUP sequences) and the ZymTri_2023 TE library; all set in `config/config.yaml`.

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml -n     # dry run
snakemake -s workflow/Snakefile --configfile config/config.yaml -j 4
```
Normally run through `../run_TE.sh`, which continues with `TE_00_inputs.py` and `TE_01_SV_TE.py`.
Tools: snakemake, minimap2, python3 (no extra packages).

Update the paths in `config/config.yaml` and `config/samples.tsv` before running on another system.
