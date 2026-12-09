#!/usr/bin/env python3
"""Prepare external figure/table inputs and Euler mappability links.

WP2_ROOT selects the input tree; LOCAL_OUT selects the local source-data output.
"""

import os
from pathlib import Path
import shutil


FILES = (
    "dim2_absent.bed",
    "data/01_annotations/ZymTri_2023.manCurTE.v1_0.fasta",
    "data/09_PacBio/FINAL/pacbio_samples.tsv",
    "data/09_PacBio/FINAL/pacbio_strains.tsv",
    "data/05_RNAseq/FINAL/qc/qc_summary.tsv",
    "data/05_RNAseq/FINAL/telocal_version.txt",
    "data/05_RNAseq/FINAL/tetranscripts_version.txt",
    "data/08_ChIPseq/FINAL/qc/read_table.tsv",
    "data/08_ChIPseq/FINAL/qc/peak_overlap.tsv",
    "data/08_ChIPseq/FINAL/qc/2wtParent/per_mark/H3K4me2_correlation.tsv",
    "data/08_ChIPseq/FINAL/qc/2wtParent/per_mark/H3K4me2_fingerprint_metrics.tsv",
    "data/08_ChIPseq/FINAL/qc/2wtParent/per_mark/H3K9me3_correlation.tsv",
    "data/08_ChIPseq/FINAL/tool_versions_chip_env.txt",
    "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/H3K27me3_WT_diffbind_OFFSETS.csv",
    "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/H3K27me3_dim2_diffbind_OFFSETS.csv",
    "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/H3K4me2_WT_diffbind_OFFSETS.csv",
    "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/H3K4me2_dim2_diffbind_OFFSETS.csv",
    "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/H3K9me3_WT_diffbind_OFFSETS.csv",
    "data/08_ChIPseq/FINAL/2wtParent/7_diffbind/H3K9me3_dim2_diffbind_OFFSETS.csv",
    "FINAL/HPC_pipelines/methods/00.assembly_stats.tsv",
    "FINAL/HPC_pipelines/methods/00.assembly_stats_per_chromosome.tsv",
    "FINAL/HPC_pipelines/methods/00.assembly_mito_blocks.bed",
)

READ_MAPPABILITY = (
    "CHIP/read_mappability_2wtParent_IPO323_WT_parent.tsv",
    "CHIP/read_mappability_2wtParent_IPO323_WT_parent_dim2SC1.tsv",
    "CHIP/read_mappability_2own_IPO323_WT_18C_R3_SC2.tsv",
)


def main():
    root = Path(os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2"))
    local_out = Path(os.environ.get("LOCAL_OUT", str(root / "FINAL/local/out")))
    destination = local_out / "figure_inputs"
    copies = [(root / name, destination / name) for name in FILES]
    links = [(root / "FINAL/local/out" / name, local_out / name) for name in READ_MAPPABILITY]
    missing = [source for source, _ in copies + links if not source.is_file()]
    if missing:
        raise SystemExit("Missing figure/table inputs:\n" + "\n".join(map(str, missing)))
    for source, target in copies:
        if target.is_symlink() or source.resolve() == target.resolve():
            raise SystemExit(f"Refusing to overwrite input through {target}")
    for source, target in links:
        if target.is_symlink():
            if target.resolve() != source.resolve():
                raise SystemExit(f"Unexpected existing link: {target}")
        elif target.exists():
            raise SystemExit(f"Refusing to replace existing file: {target}")
    for source, target in copies:
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    for source, target in links:
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.is_symlink():
            target.symlink_to(source.absolute())
    print(f"Prepared {len(copies)} figure/table inputs in {destination}")
    print(f"Linked {len(links)} Euler read-mappability inputs under {local_out / 'CHIP'}")


if __name__ == "__main__":
    main()
