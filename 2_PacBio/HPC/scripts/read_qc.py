#!/usr/bin/env python3
"""
read_qc.py <sample> <out.tsv>   (reads 'samtools view <ccs.bam>' on stdin)
HiFi read statistics per sample: reads, yield, mean/median/N50 read length, median and fraction >= Q20/Q30 of the
read accuracy (PacBio 'rq' tag, QV = -10 log10(1 - rq)), fraction of reads carrying 5mC tags (MM/Mm).
"""
import sys, math, array
sample, out = sys.argv[1], sys.argv[2]
L, Q = array.array("I"), array.array("f")
mm = 0
for line in sys.stdin:
    f = line.split("\t", 11)
    L.append(len(f[9]))
    rest = f[11] if len(f) > 11 else ""
    q = float("nan")
    i = rest.find("rq:f:")
    if i >= 0:
        rq = float(rest[i + 5:].split("\t", 1)[0])
        q = 60.0 if rq >= 0.999999 else -10 * math.log10(1 - rq)
    Q.append(q)
    if "\tMM:Z:" in "\t" + rest or "\tMm:Z:" in "\t" + rest:
        mm += 1
n = len(L)
if n == 0:
    sys.exit("ERROR: no reads")
s = sorted(L); tot = sum(s); c = 0
for x in reversed(s):
    c += x
    if c >= tot / 2:
        n50 = x; break
qs = sorted(q for q in Q if q == q)
row = dict(sample=sample, hifi_reads=n, yield_bp=tot, mean_read_length=round(tot / n), median_read_length=s[n // 2],
           read_N50=n50, median_read_QV=round(qs[len(qs) // 2], 1) if qs else "NA",
           pct_reads_QV20=round(100 * sum(q >= 20 for q in qs) / max(len(qs), 1), 2) if qs else "NA",
           pct_reads_QV30=round(100 * sum(q >= 30 for q in qs) / max(len(qs), 1), 2) if qs else "NA",
           pct_reads_5mC_tags=round(100 * mm / n, 2))
with open(out, "w") as fh:
    fh.write("\t".join(row) + "\n" + "\t".join(map(str, row.values())) + "\n")
print(row)
