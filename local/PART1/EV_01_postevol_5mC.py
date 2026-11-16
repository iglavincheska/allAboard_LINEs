#!/usr/bin/env python3
"""Post-evolution 5mC: genome-wide, TE-loci and CDS CpG methylation for every evolved sample (T27 populations and
single colonies, 18 C) and its parent, and the change from the parent (Fig 1d, Supp Fig 3a, Supp Table 3).

Same definition as the parent analysis (5mC_01_parent_contexts.py):
  genome-wide  mean over all nuclear CpG sites with data (pb-CpG-tools 'combined' score = % methylated molecules)
  TE loci      the same mean over CpG sites inside TE loci (Earl Grey BED minus CDS, merged; WT-parent annotation)
  CDS          the same mean over CpG sites inside CDS (lifted gene annotation, merged)
All samples of a strain are mapped to that strain's WT-parent assembly, so one set of intervals per strain.

Samples and parents: data/09_PacBio/FINAL/pacbio_samples.tsv (type population / single colony; parent_normal =
the sample's parent). Bigwig = data/09_PacBio/FINAL/5mC/<sample>.cpg.combined.bw.

Output (local/out/):
  EV_5mC_per_sample.tsv   one row per parent and evolved sample: n_cpg, mean_meth, te_mean_meth, cds_mean_meth
                          (+ te_n_cpg, cds_n_cpg); for evolved samples also the parent's values and
                          delta_* = evolved - parent (percentage points)
Run: python EV_01_postevol_5mC.py      (a few minutes; reads 37 bigwigs)
"""
import os
import numpy as np
import pandas as pd
import lib5mc as L

PB = f"{L.WP2}/data/09_PacBio/FINAL"
SAMPLES = f"{PB}/pacbio_samples.tsv"
OUT = os.path.join(L.LOCAL_OUT, "EV_5mC_per_sample.tsv")
EVOLVED_TYPES = ["population", "single colony"]


def parse_bed(path):
    iv = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return iv


def strain_intervals(strain):
    """{'TE': {chrom: merged intervals (BED minus CDS)}, 'CDS': {chrom: merged intervals}}"""
    cds = {c: L.merge_intervals(v) for c, v in L.parse_gff_cds(L.annot(strain, "cds_gff")).items()}
    tes = parse_bed(L.annot(strain, "te_bed"))
    te = {}
    for chrom, ivs in tes.items():
        cds_ivs = cds.get(chrom, [])
        starts = [s for s, _ in cds_ivs]
        pieces = []
        for s, e in ivs:
            pieces += L.remove_cds((s, e), cds_ivs, starts)
        te[chrom] = L.merge_intervals(pieces)
    return {"TE": te, "CDS": cds}


def mean_in(arr, ivs_by_chrom):
    ssum, n = 0.0, 0
    for c, ivs in ivs_by_chrom.items():
        if c not in arr or not ivs:
            continue
        starts, cum = arr[c]
        ps = np.array([a for a, _ in ivs]); pe = np.array([b for _, b in ivs])
        lo, hi = np.searchsorted(starts, ps), np.searchsorted(starts, pe)
        ssum += (cum[hi] - cum[lo]).sum(); n += int((hi - lo).sum())
    return (ssum / n if n else np.nan), n


def main():
    os.makedirs(L.LOCAL_OUT, exist_ok=True)
    s = pd.read_csv(SAMPLES, sep="\t")
    s["parent"] = np.where(s.parent_normal == "parent", s["sample"], s.parent_normal)
    s = s[(s.parent_normal == "parent") | s["type"].isin(EVOLVED_TYPES)]
    rows = []
    for strain in L.STRAIN_ORDER:
        ivs = strain_intervals(strain)
        for r in s[s.strain == strain].itertuples():
            arr, _ = L.load_bw(os.path.join(L.BW_DIR, f"{r.sample}.cpg.combined.bw"))
            v = np.concatenate([np.diff(cum) for _, cum in arr.values()])
            te_m, te_n = mean_in(arr, ivs["TE"])
            cds_m, cds_n = mean_in(arr, ivs["CDS"])
            rows.append({"strain": strain, "genotype": r.genotype, "dim2_status": r.dim2_status, "type": r.type,
                         "sample": r.sample, "parent": r.parent, "n_cpg": len(v), "mean_meth": v.mean(),
                         "te_n_cpg": te_n, "te_mean_meth": te_m, "cds_n_cpg": cds_n, "cds_mean_meth": cds_m})
            print(f"{r.sample}: genome {v.mean():.2f}  TE {te_m:.2f}  CDS {cds_m:.2f}")
    t = pd.DataFrame(rows)
    par = t[t["sample"] == t.parent].set_index("sample")
    for col in ("mean_meth", "te_mean_meth", "cds_mean_meth"):
        t[f"parent_{col}"] = t.parent.map(par[col])
        t[f"delta_{col}"] = np.where(t["sample"] == t.parent, np.nan, t[col] - t[f"parent_{col}"])
    t.to_csv(OUT, sep="\t", index=False)
    print("Wrote", OUT)


if __name__ == "__main__":
    main()
