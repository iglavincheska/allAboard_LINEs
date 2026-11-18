"""New TE insertions of WT 18C R3 SC2 (shared by CHIP_03, CHIP_04 and GENE_01).

Calls   the pbsv / TrEMOLO calls of TE_01 (local/out/TE/05.T27_TE_unique_IPO323_WT.tsv) whose samples include R3_SC2;
        WT parent coordinates (chrom, pos).
SC2     the inserted sequence in the SC2 assembly = SC2-only sequence (cs "-" op) of >= PAF_MIN_LEN bp within PAF_WIN bp
        of the call in the WT parent -> SC2 alignment (local/out/CHIP/IPO323_WT_parent_to_SC2.paf; minimap2 -x asm5
        -c --cs SC2.fa WT_parent.fa; + strand, MAPQ >= 20); the largest one if several. Calls without it have
        in_SC2_assembly = False (no SC2 coordinates).
"""
import os
import re
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
CALLS = os.path.join(LOCAL_OUT, "TE", "05.T27_TE_unique_IPO323_WT.tsv")
PAF = os.path.join(LOCAL_OUT, "CHIP", "IPO323_WT_parent_to_SC2.paf")
SC2_TAG = "R3_SC2"
PAF_MIN_LEN = 300
PAF_WIN = 100
_CS = re.compile(r"(:\d+|\*[a-z][a-z]|[+\-][A-Za-z]+|~[a-z]{2}\d+[a-z]{2})")


def paf_insertions(paf=PAF, min_len=PAF_MIN_LEN):
    """SC2-only sequence >= min_len: chrom / pos (WT parent, 0-based), sc2_chrom, sc2_start, sc2_end (0-based, half-open),
    len."""
    rows = []
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or f[4] != "+" or int(f[11]) < 20:
            continue
        cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
        if cs is None:
            continue
        q, t = int(f[2]), int(f[7])
        for op in _CS.findall(cs):
            if op[0] == ":":
                n = int(op[1:])
                q += n
                t += n
            elif op[0] == "*":
                q += 1
                t += 1
            elif op[0] == "+":
                q += len(op) - 1
            elif op[0] == "-":
                n = len(op) - 1
                if n >= min_len:
                    rows.append((f[0], q, f[5], t, t + n, n))
                t += n
    return pd.DataFrame(rows, columns=["chrom", "pos", "sc2_chrom", "sc2_start", "sc2_end", "len"])


def sc2_insertions():
    """one row per SC2 call: cluster, chrom, pos, fam_label, samples, found_in, callers, paf_len, sc2_chrom,
    sc2_start, sc2_end, in_SC2_assembly."""
    u = pd.read_csv(CALLS, sep="\t", dtype={"chrom": str})
    s = u[u.samples.str.contains(SC2_TAG)][["cluster", "chrom", "pos", "fam_label", "samples", "found_in",
                                            "callers"]].reset_index(drop=True)
    P = paf_insertions()
    hit = []
    for c, p in zip(s.chrom, s.pos):
        x = P[(P.chrom == c) & ((P.pos - p).abs() <= PAF_WIN)]
        hit.append(x.loc[x.len.idxmax()] if len(x) else None)
    s["paf_len"] = [h.len if h is not None else np.nan for h in hit]
    s["sc2_chrom"] = [h.sc2_chrom if h is not None else None for h in hit]
    s["sc2_start"] = [h.sc2_start if h is not None else np.nan for h in hit]
    s["sc2_end"] = [h.sc2_end if h is not None else np.nan for h in hit]
    s["in_SC2_assembly"] = s.paf_len.notna()
    return s
