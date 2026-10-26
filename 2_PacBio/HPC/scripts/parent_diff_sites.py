#!/usr/bin/env python3
"""
parent_diff_sites.py --vcf-or-bed <file> [...] --fam1058 <bed> --tes <bed> --engines <bed> --out <prefix>
Where do the SNPs of a parent vs the WT-ancestor assembly lie (e.g. +dim2 parent vs IPO323 WT)?
Input: GATK <parent>.parent_snps.bed and/or a Clair3 merge_output.vcf.gz (PASS SNPs).
Per input: SNPs in family 1058 copies (fragments < 200 bp apart on one chromosome joined into copies), in the
candidate engines, in other TEs, outside TEs; C>T/G>A (RIP-like) fraction; and per 1058 copy the number of SNPs and
SNPs per kb, ranked (a copy present only in the WT assembly attracts reads of other copies -> many apparent SNPs).
Outputs: <prefix>.summary.tsv, <prefix>.per_1058_copy.tsv, <prefix>.sites.tsv
"""
import argparse, gzip, collections, bisect
ap = argparse.ArgumentParser()
ap.add_argument("--input", nargs="+", required=True)
ap.add_argument("--fam1058", required=True); ap.add_argument("--tes", required=True); ap.add_argument("--engines", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

def bed(path, join=0):
    d = collections.defaultdict(list)
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        d[f[0]].append([int(f[1]), int(f[2]), f[3] if len(f) > 3 else "."])
    for c in d:
        d[c].sort()
        if join:
            m = []
            for s, e, n in d[c]:
                if m and s - m[-1][1] < join:
                    m[-1][1] = max(m[-1][1], e)
                else:
                    m.append([s, e, n])
            d[c] = m
    return d

def hit(d, c, pos):        # pos 1-based
    for s, e, n in d.get(c, []):
        if s < pos <= e:
            return f"{c}:{s + 1}-{e}", n
    return None, None

copies, tes, eng = bed(a.fam1058, join=200), bed(a.tes), bed(a.engines)

def read_sites(p):
    out = []
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        for l in fh:
            if l.startswith("#") or not l.strip():
                continue
            f = l.rstrip("\n").split("\t")
            if p.endswith(".bed"):
                out.append((f[0], int(f[2]), f[3], f[4]))
            elif f[6] == "PASS" and len(f[3]) == 1 and all(len(x) == 1 for x in f[4].split(",")):
                out.append((f[0], int(f[1]), f[3], f[4].split(",")[0]))
    return out

summ = []; percopy = collections.defaultdict(lambda: collections.Counter()); rows = []
for p in a.input:
    tag = p.split("/")[-1]
    S = read_sites(p); cnt = collections.Counter(); rip = 0
    for c, pos, ref, alt in S:
        cp, _ = hit(copies, c, pos); en, _ = hit(eng, c, pos); te, tname = hit(tes, c, pos)
        cls = "engine_1058" if en else ("fam_1058" if cp else ("other_TE" if te else "non_TE"))
        cnt[cls] += 1
        r = (ref, alt) in (("C", "T"), ("G", "A")); rip += r
        if cp:
            percopy[cp][tag] += 1
        rows.append((tag, c, pos, ref, alt, cls, cp or "", tname or "", int(r)))
    n = len(S)
    summ.append((tag, n, cnt["engine_1058"], cnt["fam_1058"], cnt["other_TE"], cnt["non_TE"],
                 round(100 * (cnt["engine_1058"] + cnt["fam_1058"]) / max(n, 1), 1), round(100 * rip / max(n, 1), 1)))
gsize_1058 = sum(e - s for c in copies for s, e, _ in copies[c])
with open(f"{a.out}.summary.tsv", "w") as fh:
    fh.write("input\tSNPs\tin_1058_engines\tin_other_1058_copies\tin_other_TEs\toutside_TEs\tpct_in_1058\tpct_CT_GA\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in summ)
    fh.write(f"# family 1058 copies cover {gsize_1058:,} bp\n")
tags = [p.split("/")[-1] for p in a.input]
with open(f"{a.out}.per_1058_copy.tsv", "w") as fh:
    fh.write("copy\tlength_bp\tengine\t" + "\t".join(f"SNPs_{t}" for t in tags) + "\t" + "\t".join(f"per_kb_{t}" for t in tags) + "\n")
    def L(cp): s, e = cp.split(":")[1].split("-"); return int(e) - int(s) + 1
    for cp in sorted(percopy, key=lambda k: -max(percopy[k].values())):
        c = cp.split(":")[0]; s = int(cp.split(":")[1].split("-")[0])
        fh.write(f"{cp}\t{L(cp)}\t{'yes' if hit(eng, c, s + 100)[0] else ''}\t" + "\t".join(str(percopy[cp][t]) for t in tags)
                 + "\t" + "\t".join(f"{1000 * percopy[cp][t] / L(cp):.1f}" for t in tags) + "\n")
with open(f"{a.out}.sites.tsv", "w") as fh:
    fh.write("input\tchrom\tpos\tref\talt\tclass\tfam1058_copy\tTE\tCT_GA\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
print(open(f"{a.out}.summary.tsv").read()); print("".join(open(f"{a.out}.per_1058_copy.tsv").readlines()[:12]))
