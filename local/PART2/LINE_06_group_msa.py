#!/usr/bin/env python3
"""LINE_06_group_msa.py -- alternative to the pairwise sequence groups of LINE_01: one multiple sequence alignment
of all new insertions, and groups defined on the p-distance of that alignment.

Why       LINE_01 groups insertions from all-against-all blastn (d = 1 - identity, pairs covering < 80 % of the
          shorter sequence set to distance 1; average linkage; cut at 1 - 99/100). That is a pairwise, local
          criterion. An alignment of all sequences at once is an independent route to the same partition, and the
          agreement between the two is reported by LINE_07.

Input     local/out/LINEs/05.LINEs.1_oriented.fa   insertions in sense orientation (LINE_01, step 2)
Method    MAFFT --auto, one thread (more than one makes MAFFT non-deterministic). For each pair, p-distance is the
          fraction of differing positions among the alignment columns where BOTH sequences have a base (pairwise
          deletion of gaps), so a truncated copy is compared only over its own span; pairs overlapping in fewer
          than MIN_OVERLAP columns are treated as unrelated (p = 1). Average-linkage clustering, cut at P_CUT.
Output    local/out/LINEs/05.LINEs.6_msa.fa           the alignment
          local/out/LINEs/05.LINEs.6_msa_pdistance.tsv  pairwise p-distance matrix
          local/out/LINEs/05.LINEs.6_msa_groups.tsv   id, msa_cluster (every cluster numbered, singletons included),
                                                      msa_group (M1.. by size, "singleton" for one-member clusters)
Usage     python /Users/iglavinchesk/WP2/FINAL/local/LINE_06_group_msa.py
          python /Users/iglavinchesk/WP2/FINAL/local/LINE_06_group_msa.py --alignment <file>   (skip MAFFT)
"""
import argparse
import os
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT_DIR = os.path.join(LOCAL_OUT, "LINEs")
IN_FASTA = os.path.join(OUT_DIR, "05.LINEs.1_oriented.fa")
ALN = os.path.join(OUT_DIR, "05.LINEs.6_msa.fa")
OUT_D = os.path.join(OUT_DIR, "05.LINEs.6_msa_pdistance.tsv")
OUT_G = os.path.join(OUT_DIR, "05.LINEs.6_msa_groups.tsv")

MAFFT = "mafft"
MAFFT_THREADS = 1         # > 1 makes MAFFT non-deterministic
P_CUT = 0.02              # groups = average-linkage clusters at p-distance <= this
MIN_OVERLAP = 100         # columns both sequences must span for the pair to be comparable
LINKAGE = "average"


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def align(src, dst):
    if not os.path.exists(src):
        sys.exit(f"missing {src} -- run LINE_01 first")
    with open(dst, "w") as out:
        subprocess.run([MAFFT, "--auto", "--thread", str(MAFFT_THREADS), src],
                       stdout=out, stderr=subprocess.DEVNULL, check=True)
    print(f"  MAFFT --auto -> {dst}")


def pdistance(aln):
    """pairwise p-distance with pairwise deletion of gaps; p = 1 when the overlap is below MIN_OVERLAP"""
    ids = list(aln)
    M = np.array([list(aln[i].upper()) for i in ids])
    base = np.isin(M, ["A", "C", "G", "T"])
    n = len(ids)
    P = np.zeros((n, n))
    for a in range(n):
        both = base[a] & base[a + 1:]                       # (n-a-1, L)
        diff = (M[a] != M[a + 1:]) & both
        ov = both.sum(1)
        p = np.where(ov >= MIN_OVERLAP, diff.sum(1) / np.maximum(ov, 1), 1.0)
        P[a, a + 1:] = P[a + 1:, a] = p
    return pd.DataFrame(P, index=ids, columns=ids)


def groups(P):
    Z = linkage(squareform(P.to_numpy(), checks=False), method=LINKAGE)
    raw = fcluster(Z, t=P_CUT, criterion="distance")
    sz = pd.Series(raw).value_counts()
    rk = {c: i + 1 for i, c in enumerate(sz.index)}
    return pd.DataFrame({"id": P.index, "msa_cluster": raw,
                         "msa_group": [f"M{rk[c]}" if sz[c] > 1 else "singleton" for c in raw]})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", help="use this alignment instead of running MAFFT")
    a = ap.parse_args()
    os.makedirs(OUT_DIR, exist_ok=True)
    aln_path = a.alignment or ALN
    if not a.alignment:
        align(IN_FASTA, aln_path)
    aln = read_fasta(aln_path)
    L = {len(s) for s in aln.values()}
    if len(L) != 1:
        sys.exit(f"{aln_path} is not an alignment (sequence lengths {sorted(L)[:5]}...)")
    print(f"  {len(aln)} sequences, {L.pop()} columns")
    P = pdistance(aln)
    P.round(5).to_csv(OUT_D, sep="\t")
    G = groups(P)
    G.to_csv(OUT_G, sep="\t", index=False)
    n_g = G.loc[G.msa_group != "singleton", "msa_group"].nunique()
    print(f"  p-distance <= {P_CUT}, {LINKAGE} linkage: {n_g} groups, "
          f"{int((G.msa_group == 'singleton').sum())} singletons, "
          f"largest {int(G.msa_group.value_counts().drop('singleton', errors='ignore').max())}")
    print(f"  -> {OUT_D}\n  -> {OUT_G}")


if __name__ == "__main__":
    main()
