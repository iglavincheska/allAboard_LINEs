#!/usr/bin/env python3
"""
make_reference.py <assembly.fa> <mito.fa> <out.fa> [--width 60]
WT-ancestor assembly + mitochondrial genome as decoy contig 'mt', rewritten as clean FASTA:
uniform line width, no CR characters or blank lines, newline at the end of every record (concatenating the raw files
breaks samtools faidx when a file lacks its final newline or has mixed line lengths).
Stops if: the mito file has != 1 record, the assembly already has a sequence 'mt', or a sequence has non-IUPAC characters.
"""
import sys, re, argparse
ap = argparse.ArgumentParser()
ap.add_argument("asm"); ap.add_argument("mito"); ap.add_argument("out")
ap.add_argument("--width", type=int, default=60)
a = ap.parse_args()
OK = re.compile(r"^[ACGTNRYKMSWBDHVacgtnrykmswbdhv]*$")

def read(path):
    recs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip().replace("\r", "")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].split()[0], []
            else:
                if not OK.match(line):
                    sys.exit(f"ERROR: {path}: unexpected characters in sequence {name}: {line[:40]}")
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs

asm, mito = read(a.asm), read(a.mito)
if len(mito) != 1:
    sys.exit(f"ERROR: {a.mito} has {len(mito)} records (expected 1): {[n for n, _ in mito]}")
if any(n == "mt" for n, _ in asm):
    sys.exit("ERROR: assembly already contains a sequence named 'mt'")
names = [n for n, _ in asm]
if len(set(names)) != len(names):
    sys.exit("ERROR: duplicated sequence names in the assembly")
with open(a.out, "w") as out:
    for n, s in asm + [("mt", mito[0][1])]:
        out.write(f">{n}\n")
        for i in range(0, len(s), a.width):
            out.write(s[i:i + a.width] + "\n")
print(f"{len(asm)} assembly sequences ({sum(len(s) for _, s in asm):,} bp) + mt ({len(mito[0][1]):,} bp) -> {a.out}")
