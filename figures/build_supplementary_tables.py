#!/usr/bin/env python3
"""Build Supplementary Tables 2-10 and 13-16.

Tables 2 and 3 are built by their own F_STable{n}.py; Tables 4-10 by
SuppTables.py.  Table 1 and Tables 11-16 are curated and supplied under
reference/tables/, not generated, so they are not dispatched here (the
F_STable1, F_STable4 and EulerTables scripts were removed as unused)."""
import argparse
import os
from pathlib import Path
import subprocess
import sys


FIGDIR = Path(os.path.abspath(__file__)).parent
TABLES = tuple(range(2, 11)) + tuple(range(13, 17))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=int, choices=TABLES, help="build one final table")
    args = parser.parse_args()
    selected = [args.table] if args.table is not None else TABLES
    for number in selected:
        if number <= 3:
            command = [f"F_STable{number}.py"]
        elif number <= 10:
            command = ["SuppTables.py", "--table", str(number)]
        else:                                   # 13-16: HPC sequencing/QC stats
            command = ["EulerTables.py", "--table", str(number)]
        print(f"== Supplementary Table {number}", flush=True)
        subprocess.run([sys.executable, str(FIGDIR / command[0]), *command[1:]], check=True)


if __name__ == "__main__":
    main()
