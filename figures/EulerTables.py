#!/usr/bin/env python3
"""Build Supplementary Tables 13-16 from locally staged Euler QC results.

The original methods-table builders are reused from HPC_pipelines/methods.
Assembly statistics come from FINAL/HPC_pipelines/methods; the other inputs
come from the PacBio, RNA-seq and ChIP-seq FINAL directories under WP2/data.
No data are fetched from Euler. Set FIGURE_INPUTS_ROOT to use prepared inputs,
or WP2_ROOT to use another WP2 data root.
"""
import argparse
import importlib.util
import os
from pathlib import Path
import shutil
import tempfile

from openpyxl import load_workbook


FIGDIR = Path(os.path.abspath(__file__)).parent
WP2 = Path(os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2"))
FIGURE_INPUTS = Path(os.environ.get("FIGURE_INPUTS_ROOT", str(FIGDIR.parent / "input_data" / "methods_qc")))
METHODS = FIGDIR / "00.methods_tables.py"
OUT = FIGDIR / "output_renumbered"
# Final deposit numbering: PacBio=13, assembly=14, RNA-seq=15, ChIP=16.
# (The original 12-15 predated Tables 11 and 12 -- WW metadata and primers.)
TABLES = {
    13: ("table_pacbio", "SupTable_PacBio.xlsx"),
    14: ("assemblies_xlsx", "SupTable_assemblies.xlsx"),
    15: ("table_rnaseq", "SupTable_RNAseq.xlsx"),
    16: ("table_chip", "SupTable_ChIPseq.xlsx"),
}
ASSEMBLY_FILES = (
    "00.assembly_stats.tsv",
    "00.assembly_stats_per_chromosome.tsv",
    "00.assembly_mito_blocks.bed",
)


def load_methods():
    spec = importlib.util.spec_from_file_location("euler_methods_tables", METHODS)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load methods-table builders from {METHODS}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.PB = str(FIGURE_INPUTS / "data/09_PacBio/FINAL")
    module.RNA = str(FIGURE_INPUTS / "data/05_RNAseq/FINAL")
    module.CHIPD = str(FIGURE_INPUTS / "data/08_ChIPseq/FINAL")
    module.SELF = "FINAL/figures/EulerTables.py"
    return module


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=int, choices=TABLES, help="build one Euler table")
    args = parser.parse_args()
    methods = load_methods()
    selected = [args.table] if args.table is not None else TABLES

    with tempfile.TemporaryDirectory(prefix="wp2-euler-tables-") as temp:
        scratch = Path(temp)
        methods.TAB = str(scratch)
        # The legacy ChIP builder writes auxiliary TSVs under W; keep them in scratch.
        methods.W = str(scratch)
        if 14 in selected:
            assembly_dir = FIGURE_INPUTS / "FINAL/HPC_pipelines/methods"
            required = assembly_dir / ASSEMBLY_FILES[0]
            if not required.is_file():
                raise SystemExit(f"Table 13: missing: {required}")
            for name in ASSEMBLY_FILES:
                src = assembly_dir / name
                if src.is_file():
                    shutil.copy2(src, scratch / name)
        for number in selected:
            builder, filename = TABLES[number]
            print(f"== Supplementary Table {number}", flush=True)
            try:
                getattr(methods, builder)()
            except methods.Missing as error:
                raise SystemExit(f"Table {number}: {error}") from error
            workbook_path = scratch / filename
            workbook = load_workbook(workbook_path)
            legend = workbook["Legend"]["A2"]
            legend.value = f"Supplementary Table {number}. {legend.value}"
            workbook.save(workbook_path)
            workbook.close()
            OUT.mkdir(parents=True, exist_ok=True)
            destination = OUT / f"F_STable{number}.xlsx"
            shutil.copy2(workbook_path, destination)
            print(f"Wrote {destination}", flush=True)


if __name__ == "__main__":
    main()
