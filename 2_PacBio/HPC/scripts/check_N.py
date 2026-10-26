#!/usr/bin/env python3
"""check_N.py <fasta> <max_N_fraction> - print length and N fraction per sequence; exit 1 if any exceeds the limit."""
import sys
fa, lim = sys.argv[1], float(sys.argv[2])
seqs, name = {}, None
for line in open(fa):
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = [0, 0]
    else:
        l = line.strip().upper(); seqs[name][0] += len(l); seqs[name][1] += l.count("N")
bad = []
for n, (L, N) in seqs.items():
    print(f"{n}\t{L}\tN_fraction={N / max(L, 1):.3f}")
    if N / max(L, 1) > lim:
        bad.append(n)
if bad:
    sys.exit(f"ERROR: sequences with > {lim:.0%} N: {bad}")
