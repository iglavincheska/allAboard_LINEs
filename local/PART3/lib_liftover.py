"""Point liftover from a minimap2 PAF with cs tags (query = source assembly, target = destination assembly).

Made with:  minimap2 -x asm5 -c --cs -t 4 <target.fa> <query.fa> > <query>_to_<target>.paf
Only + strand alignments with MAPQ >= MIN_MAPQ are used; a position covered by several alignments is lifted with the
longest one. A position inside query-only sequence (cs "+", absent from the target) maps to the target position where
that sequence is missing. Positions are 0-based.
"""
import re
from bisect import bisect_right
import numpy as np

MIN_MAPQ = 20
_CS = re.compile(r"(:\d+|\*[a-z][a-z]|[+\-][A-Za-z]+|~[a-z]{2}\d+[a-z]{2})")


class Lift:
    def __init__(self, paf, min_mapq=MIN_MAPQ):
        self.aln = {}                                      # query chrom -> list of (qs, qe, tname, qstarts, tstarts, lens)
        for line in open(paf):
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or f[4] != "+" or int(f[11]) < min_mapq:
                continue
            cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
            if cs is None:
                continue
            q, t = int(f[2]), int(f[7])
            qst, tst, ln = [], [], []
            for op in _CS.findall(cs):
                if op[0] in ":*":
                    n = int(op[1:]) if op[0] == ":" else 1
                    if ln and qst[-1] + ln[-1] == q and tst[-1] + ln[-1] == t:
                        ln[-1] += n
                    else:
                        qst.append(q), tst.append(t), ln.append(n)
                    q += n
                    t += n
                elif op[0] == "+":                         # in the query only
                    q += len(op) - 1
                elif op[0] == "-":                         # in the target only
                    t += len(op) - 1
            self.aln.setdefault(f[0], []).append((int(f[2]), int(f[3]), f[5], np.array(qst), np.array(tst),
                                                  np.array(ln)))
        for v in self.aln.values():
            v.sort(key=lambda a: a[1] - a[0], reverse=True)

    def point(self, chrom, p):
        """(target chrom, target position) or (None, nan)."""
        for qs, qe, tn, qst, tst, ln in self.aln.get(chrom, ()):
            if not qs <= p < qe:
                continue
            k = bisect_right(qst, p) - 1
            if k < 0:
                return tn, int(tst[0])
            if p < qst[k] + ln[k]:
                return tn, int(tst[k] + p - qst[k])
            return tn, int(tst[k] + ln[k])                 # inside query-only sequence: the gap position
        return None, np.nan
