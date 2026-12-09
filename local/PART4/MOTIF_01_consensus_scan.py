#!/usr/bin/env python3
"""MOTIF_01_consensus_scan.py — known TF motifs on the consensus of every sequence group of the new IPO323 WT
insertions, against shuffled versions of the same consensus (step 1 of 2; step 2 = MOTIF_02_sea.py).

Consensus  the sequence-group consensuses of the new IPO323 WT insertions (PART2 LINE_01 section 4:
           local/out/LINEs/05.LINEs.1_group_consensus.fa; G11 = fam_1058 (pilot), the others passenger families).
Scan       FIMO (p < 1e-4, background = 1st-order Markov model of the WT parent genome) with JASPAR 2024 CORE fungi
           non-redundant, both strands. Every site: start / stop (1-based, on the consensus), strand, position
           relative to the consensus length and region (5' end = starts in the first END_BP bp, 3' end = ends in the
           last END_BP bp, else body).
Null       per consensus N_SHUFFLE dinucleotide-shuffled copies (fasta-shuffle-letters -kmer 2, seed 1), scanned the
           same way; per group x motif: observed sites, mean sites in the shuffles, % shuffles with >= 1 site,
           P_shuffle = (1 + shuffles with >= the observed sites) / (N_SHUFFLE + 1) (1 if no observed site), BH per group.
           The same null per group x motif for sites in the first END_BP bp only (P_shuffle_5p, P_BH_5p).
Outputs  local/out/MOTIF/
  MOTIF01_consensus_sites.tsv       every FIMO site on the consensuses (+ family, length, region)
  MOTIF01_consensus_enrichment.tsv  group x motif: observed / shuffled sites (whole consensus and first END_BP bp),
                                    P_shuffle, P_BH, P_shuffle_5p, P_BH_5p; + TF name, class, family
Run (after PART2 LINE_01; MEME suite in the env of MOTIF_CONDA_RUN, default conda run -n macs3):
  python /Users/iglavinchesk/WP2/FINAL/local/MOTIF_01_consensus_scan.py
"""
import os
import shutil
import sys
import tempfile
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_motif as L  # noqa: E402

N_SHUFFLE = 1000
END_BP = 100


def region(start, stop, length):
    return np.where(start <= END_BP, "5' end", np.where(stop > length - END_BP, "3' end", "body"))


def main():
    for f in (L.GROUP_FA, L.JASPAR, L.PARENT_FA):
        if not os.path.exists(f):
            raise SystemExit(f"missing input: {f}")
    os.makedirs(L.OUT, exist_ok=True)
    cons = L.consensuses()
    M = L.motifs().set_index("motif_id")
    tmp = tempfile.mkdtemp(prefix="motif01_")
    try:
        bfile = L.markov_background(tmp)
        fa = os.path.join(tmp, "cons.fa")
        L.write_fasta(fa, ((g, s) for g, (_, s) in cons.items()))
        H = L.fimo(fa, bfile).rename(columns={"sequence_name": "group"})
        H["family"] = H.group.map(lambda g: cons[g][0])
        H["cons_len"] = H.group.map(lambda g: len(cons[g][1]))
        H["rel_start"] = (H.start / H.cons_len).round(3)
        H["region"] = region(H.start, H.stop, H.cons_len)
        H = H.sort_values(["group", "start", "motif_id"])
        H[["group", "family", "cons_len", "motif_id", "motif_alt_id", "start", "stop", "strand", "rel_start", "region",
           "score", "p_value", "matched_sequence"]].to_csv(os.path.join(L.OUT, "MOTIF01_consensus_sites.tsv"),
                                                           sep="\t", index=False)
        rows = []
        for g, (fam, s) in cons.items():
            f1, fs = os.path.join(tmp, f"{g}.fa"), os.path.join(tmp, f"{g}_shuf.fa")
            L.write_fasta(f1, [(g, s)])
            with open(fs, "w") as h:
                h.write(L.sh(["fasta-shuffle-letters", "-kmer", "2", "-copies", str(N_SHUFFLE), "-seed", str(L.SEED),
                              f1]))
            names = list(L.read_fasta(fs))
            S = L.fimo(fs, bfile)
            S5 = S[S.start <= END_BP]
            null = S.groupby(["motif_id", "sequence_name"]).size().unstack(fill_value=0).reindex(columns=names,
                                                                                                 fill_value=0)
            null5 = S5.groupby(["motif_id", "sequence_name"]).size().unstack(fill_value=0).reindex(columns=names,
                                                                                                   fill_value=0)
            h = H[H.group == g]
            obs, obs5 = h.groupby("motif_id").size(), h[h.start <= END_BP].groupby("motif_id").size()
            for m in sorted(set(obs.index) | set(null.index)):
                r = {"group": g, "family": fam, "cons_len": len(s), "motif_id": m}
                for suf, o, n in (("", obs, null), ("_5p", obs5, null5)):
                    k = int(o.get(m, 0))
                    v = n.loc[m].to_numpy() if m in n.index else np.zeros(len(names), int)
                    r.update({f"observed{suf}": k, f"shuffled_mean{suf}": v.mean(),
                              f"shuffled_pct_ge1{suf}": 100 * (v > 0).mean(),
                              f"P_shuffle{suf}": (1 + (v >= k).sum()) / (len(v) + 1) if k else 1.0})
                rows.append(r)
            print(f"  {g} ({fam}, {len(s)} bp): {len(h)} sites of {h.motif_id.nunique()} motifs, "
                  f"{int((h.start <= END_BP).sum())} in the first {END_BP} bp")
        E = pd.DataFrame(rows)
        for suf in ("", "_5p"):
            E[f"P_BH{suf}"] = np.nan
            for _, k in E.groupby("group").groups.items():
                E.loc[k, f"P_BH{suf}"] = L.bh(E.loc[k, f"P_shuffle{suf}"])
        E = E.join(M[["name", "class", "family"]].rename(columns={"family": "TF_family", "class": "TF_class"}),
                   on="motif_id")
        E.to_csv(os.path.join(L.OUT, "MOTIF01_consensus_enrichment.tsv"), sep="\t", index=False, float_format="%.4g")
        print(f"\ngroup x motif with P_BH < 0.05: whole consensus {int((E.P_BH < 0.05).sum())}, "
              f"first {END_BP} bp {int((E.P_BH_5p < 0.05).sum())}")
        print(E.sort_values("P_shuffle").head(15)[["group", "name", "observed", "shuffled_mean", "P_shuffle", "P_BH",
                                                   "observed_5p", "P_BH_5p"]].to_string(index=False))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
