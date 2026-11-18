#!/usr/bin/env python3
"""PART3 step 1 — genome-wide mean and SD of log2(ChIP / input) per line, mapping, mark and read type: the genome z
used by every PART3 script (lib_chip.norm), computed ONCE.

Bins     NORM_BIN bp (lib_chip) over every contig; a bin is used if its mean input coverage of the same read type
         (unique / all-read input) >= MIN_INPUT_COV and its log2 ratio is finite.
Lines    every line on its own assembly (WT parent = 2wtParent; WT SC2, +dim2 parent, +dim2 SC1 = 2own; CHIP_06), and
         the two +dim2 lines also on the WT parent assembly (2wtParent; CHIP_04 flanks).
Output   local/out/CHIP/IPO323_genome_norm.tsv  line, mapping, mark, read_type, genome_mean, genome_sd, n_bins
Run:     python CHIP_01_genome_norm.py   (needs pyBigWig)
"""
import os
import numpy as np
import pandas as pd
import pyBigWig
import lib_chip as C

COMBOS = [(C.WT_P, "2wtParent"), (C.WT_E, "2own"), (C.D_P, "2own"), (C.D_E, "2own"),   # own assemblies (CHIP_06)
          (C.D_P, "2wtParent"), (C.D_E, "2wtParent")]       # +dim2 flanks on the WT parent assembly (CHIP_04)


def main():
    rows = []
    for line, mapping in COMBOS:
        for reads in C.READS:
            inp = pyBigWig.open(C.input_path(line, mapping, reads))          # mask of this read type
            clen = inp.chroms()
            ic = {c: np.array(inp.stats(c, 0, L, type="mean", nBins=max(L // C.NORM_BIN, 1)), float)
                  for c, L in clen.items()}
            for m in C.MARKS:
                bw = pyBigWig.open(C.bw_path(line, mapping, m, reads))
                vs = []
                for c, L in clen.items():
                    v = np.array(bw.stats(c, 0, L, type="mean", nBins=max(L // C.NORM_BIN, 1)), float)
                    vs.append(v[(np.nan_to_num(ic[c]) >= C.MIN_INPUT_COV) & np.isfinite(v)])
                v = np.concatenate(vs)
                rows.append({"line": line, "mapping": mapping, "mark": m, "read_type": reads,
                             "genome_mean": v.mean(), "genome_sd": v.std(), "n_bins": len(v)})
        print(f"{line} ({mapping}) done")
    t = pd.DataFrame(rows)
    t.to_csv(C.NORM_TAB, sep="\t", index=False, float_format="%.6g")
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
