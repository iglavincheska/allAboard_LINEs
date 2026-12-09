#!/usr/bin/env python3
"""MOTIF_02_sea.py — known-motif enrichment (SEA) in the new LINE insertions and the old expressed passenger copies,
and the final motif table (Supplementary Table 10) with the consensus positions of MOTIF_01 (step 2 of 2).

Sets
  new         every unique new TE insertion of IPO323 WT (all replicates, T27 populations + single colonies; PART2 TE_01
              05.T27_TE_unique_IPO323_WT.tsv), one sequence per insertion from PART2 LINE_00
              (LINE00_IPO323_WT_TE_unique.fa: pbsv ALT allele, else TrEMOLO sequence); fam_1058 (pilot) left out.
  old_nogain  old passenger copies on the WT parent expressed without a 5mC gain (PART3 lib_groups subgroup
              "passenger: expressed, no 5mC gain"; copy coordinates from CHIP_04 IPO323_flank_sites.tsv)
  otherTEs    the shared matched other-TE copies of PART3 (CHIP_00c; "other TEs" of IPO323_flank_sites.tsv)
  genome      random windows of the WT parent assembly (nuclear chromosomes), lengths drawn from the primary set,
              BG_FOLD x the number of primary sequences, < MAX_N_FRAC N, not overlapping the old copies above
              (genes, TEs and intergenic DNA in their genomic proportions); one background per primary set
Redundancy  near-identical sequences are collapsed to one representative per set before every test (greedy, longest
            first: >= COLLAPSE_ID % identity over >= COLLAPSE_COV of the shorter sequence, blastn). Otherwise the new
            insertions, almost identical to each other, would count as many independent sequences.
Tests       new vs otherTEs, new vs genome, old_nogain vs otherTEs, old_nogain vs genome:
            sea --p primary --n control --m JASPAR (sequences scored by their best site, Fisher exact test); a motif is
            enriched if q < Q_CUT. SEA tests whole sequences, not positions within them.
Group       best consensus group of every new insertion (blastn, highest total bitscore); main group = the group with
            the most new insertions.
Final table (Supplementary Table 10) one row per motif enriched in >= 1 test: TF name, class, family, IUPAC consensus;
            per test q, enrichment ratio, % primary / control sequences with a site; enriched_new = q < Q_CUT in both
            new-insertion tests; from MOTIF_01: sites on the main-group consensus (start-stop, strand, region), sites in
            its first END_BP bp, P_BH whole consensus / first END_BP bp vs shuffles; number of new-insertion groups
            with a site (anywhere / in the first END_BP bp).
Outputs  local/out/MOTIF/
  MOTIF02_sets.tsv          every sequence used: set, id, consensus group, length, collapsed members
  MOTIF02_<test>/sea.tsv    SEA output per test (+ sea.html)
  MOTIF02_sea_all.tsv       every SEA row of the four tests
  MOTIF02_final_table.tsv   the final table (Supplementary Table 10)
Run (after MOTIF_01, PART2 LINE_00, PART3 CHIP_04; MEME suite and BLAST+ in the env of MOTIF_CONDA_RUN):
  python /Users/iglavinchesk/WP2/FINAL/local/MOTIF_02_sea.py               (all)
  python /Users/iglavinchesk/WP2/FINAL/local/MOTIF_02_sea.py --table-only  (final table from the existing outputs)
"""
import os
import shutil
import sys
import tempfile
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_motif as L  # noqa: E402

NEW_FA = os.path.join(L.LOCAL_OUT, "LINEs", "fasta", "LINE00_IPO323_WT_TE_unique.fa")
NEW_CALLS = os.path.join(L.LOCAL_OUT, "TE", "05.T27_TE_unique_IPO323_WT.tsv")
FLANK_SITES = os.path.join(L.LOCAL_OUT, "CHIP", "IPO323_flank_sites.tsv")
PILOT_FAMILIES = {"fam_1058"}
OLD_NOGAIN = "passenger: expressed, no 5mC gain"
MIN_LEN = 100
BG_FOLD = 5
MAX_N_FRAC = 0.1
COLLAPSE_ID = 99.0
COLLAPSE_COV = 0.9
Q_CUT = 0.05
END_BP = 100                                   # as MOTIF_01
TESTS = [("new_vs_otherTEs", "new", "otherTEs"), ("new_vs_genome", "new", "genome"),
         ("old_nogain_vs_otherTEs", "old_nogain", "otherTEs"), ("old_nogain_vs_genome", "old_nogain", "genome")]
SETS_F = os.path.join(L.OUT, "MOTIF02_sets.tsv")
SEA_F = os.path.join(L.OUT, "MOTIF02_sea_all.tsv")
TABLE_F = os.path.join(L.OUT, "MOTIF02_final_table.tsv")


# ------------------------------------------------------------------------------------------------ sets
def new_insertions(tmp):
    if os.path.getmtime(NEW_FA) < os.path.getmtime(NEW_CALLS):
        print("WARNING: LINE00_IPO323_WT_TE_unique.fa is older than 05.T27_TE_unique_IPO323_WT.tsv -> re-run LINE_00")
    rows = []
    for name, seq in L.read_fasta(NEW_FA).items():
        f = name.split("|")
        if f[1] in PILOT_FAMILIES:
            continue
        chrom, pos = f[3].rsplit(":", 1)
        rows.append({"copy": f"new_{f[0]}", "set": "new", "family": f[1], "chrom": chrom, "pos": int(float(pos)),
                     "seq": seq})
    N = pd.DataFrame(rows)
    N["best_group"] = N["copy"].map(L.best_group(dict(zip(N["copy"], N.seq)), tmp))
    return N


def old_copies():
    F = pd.read_csv(FLANK_SITES, sep="\t", usecols=["site", "group", "family", "chrom", "j_left", "j_right"])
    F = F[F.group.isin([OLD_NOGAIN, "other TEs"]) & (F.j_right > F.j_left)].drop_duplicates("site")
    par = L.read_fasta(L.PARENT_FA, keep=set(F.chrom))
    return pd.DataFrame({"copy": F.site, "set": F.group.map({OLD_NOGAIN: "old_nogain", "other TEs": "otherTEs"}),
                         "family": F.family, "chrom": F.chrom, "pos": F.j_left.astype(int),
                         "seq": [par[c][int(a):int(b)] for c, a, b in zip(F.chrom, F.j_left, F.j_right)],
                         "best_group": ""})


def collapse(tmp, R, tag):
    """representatives of near-identical sequences (greedy, longest first)"""
    if len(R) < 2:
        return R.assign(n_members=1, members=R["copy"])
    fa = os.path.join(tmp, f"col_{tag}.fa")
    L.write_fasta(fa, zip(R.sid, R.seq))
    txt = L.sh(["blastn", "-query", fa, "-subject", fa, "-dust", "no", "-perc_identity", str(COLLAPSE_ID),
                "-outfmt", "6 qseqid sseqid pident length qlen slen"])
    import io
    E = pd.read_csv(io.StringIO(txt), sep="\t", header=None, names=["q", "s", "pid", "len", "qlen", "slen"],
                    dtype={"q": str, "s": str})
    E = E[(E.q != E.s) & (E.len >= COLLAPSE_COV * np.minimum(E.qlen, E.slen))]
    nb = E.groupby("q").s.apply(set).to_dict()
    taken, rep = set(), {}
    for s in R.assign(n=R.seq.str.len()).sort_values("n", ascending=False).sid:
        if s in taken:
            continue
        mem = {s} | (nb.get(s, set()) - taken)
        taken |= mem
        rep[s] = mem
    sid2copy = dict(zip(R.sid, R["copy"]))
    out = R[R.sid.isin(rep)].copy()
    out["n_members"] = out.sid.map(lambda s: len(rep[s]))
    out["members"] = out.sid.map(lambda s: ",".join(sorted(sid2copy[x] for x in rep[s])))
    print(f"  {tag}: {len(R)} sequences -> {len(out)} after collapsing (>= {COLLAPSE_ID} % identity)")
    return out


def genome_windows(par, lengths, avoid, n, rng, tag):
    chroms = [c for c in par if c != "mt"]
    sizes = np.array([len(par[c]) for c in chroms], float)
    out, tries = [], 0
    while len(out) < n and tries < 200 * n:
        tries += 1
        ln = int(rng.choice(lengths))
        c = chroms[rng.choice(len(chroms), p=sizes / sizes.sum())]
        if len(par[c]) <= ln:
            continue
        s = int(rng.integers(0, len(par[c]) - ln))
        if any(s < e and s + ln > b for b, e in avoid.get(c, [])):
            continue
        seq = par[c][s:s + ln]
        if seq.count("N") > MAX_N_FRAC * ln:
            continue
        out.append({"copy": f"genome_{c}:{s}-{s + ln}", "set": f"genome (for {tag})", "family": "", "chrom": c,
                    "pos": s, "seq": seq, "best_group": "", "n_members": 1})
    G = pd.DataFrame(out)
    G["members"] = G["copy"]
    G["sid"] = [f"g{tag[:1]}{i:05d}" for i in range(len(G))]
    return G


def run_sea(tmp):
    rng = np.random.default_rng(L.SEED)
    C = pd.concat([old_copies(), new_insertions(tmp)], ignore_index=True)
    C = C[C.seq.str.len() >= MIN_LEN].reset_index(drop=True)
    C["sid"] = [f"s{i:05d}" for i in range(len(C))]
    col = {k: collapse(tmp, C[C.set == k], k) for k in ("new", "old_nogain", "otherTEs")}
    par = L.read_fasta(L.PARENT_FA)
    avoid = {}
    for r in C[C.set != "new"].itertuples():
        avoid.setdefault(r.chrom, []).append((r.pos, r.pos + len(r.seq)))
    genome = {k: genome_windows(par, col[k].seq.str.len().to_numpy(), avoid, BG_FOLD * len(col[k]), rng, k)
              for k in ("new", "old_nogain")}
    keep = ["set", "sid", "copy", "family", "best_group", "n_members", "members"]
    pd.concat([d[keep].assign(length=d.seq.str.len()) for d in list(col.values()) + list(genome.values())]) \
        .to_csv(SETS_F, sep="\t", index=False)
    X = []
    for test, prim, ctrl in TESTS:
        P, N = col[prim], genome[prim] if ctrl == "genome" else col[ctrl]
        fp, fc = os.path.join(tmp, f"{test}_p.fa"), os.path.join(tmp, f"{test}_n.fa")
        L.write_fasta(fp, zip(P.sid, P.seq))
        L.write_fasta(fc, zip(N.sid, N.seq))
        od = os.path.join(L.OUT, f"MOTIF02_{test}")
        shutil.rmtree(od, ignore_errors=True)
        L.sh(["sea", "--p", fp, "--n", fc, "--m", L.JASPAR, "--o", od])
        t = pd.read_csv(os.path.join(od, "sea.tsv"), sep="\t", comment="#")
        X.append(t.assign(test=test, n_primary=len(P), n_control=len(N)))
        print(f"SEA {test}: {len(P)} vs {len(N)} sequences; {int((t.QVALUE < Q_CUT).sum())} motifs q < {Q_CUT}")
    pd.concat(X, ignore_index=True).to_csv(SEA_F, sep="\t", index=False)


# ------------------------------------------------------------------------------------------------ final table
def final_table():
    X = pd.read_csv(SEA_F, sep="\t")
    S = pd.read_csv(SETS_F, sep="\t")
    H = pd.read_csv(os.path.join(L.OUT, "MOTIF01_consensus_sites.tsv"), sep="\t")
    E = pd.read_csv(os.path.join(L.OUT, "MOTIF01_consensus_enrichment.tsv"), sep="\t")
    M = L.motifs().set_index("motif_id")
    new = S[S.set == "new"]
    n_new = new.assign(n=new.n_members).groupby("best_group").n.sum().sort_values(ascending=False)
    main = n_new.index[0]
    ids = sorted(set(X.loc[X.QVALUE < Q_CUT, "ID"]))
    T = pd.DataFrame({"motif_id": ids})
    T["TF"] = T.motif_id.map(M.name)
    T["TF_class"] = T.motif_id.map(M["class"])
    T["TF_family"] = T.motif_id.map(M.family)
    T["consensus"] = T.motif_id.map(X.drop_duplicates("ID").set_index("ID").CONSENSUS)
    for test, _, _ in TESTS:
        x = X[X.test == test].set_index("ID")
        T[f"q_{test}"] = T.motif_id.map(x.QVALUE)
        T[f"enrichment_{test}"] = T.motif_id.map(x.ENR_RATIO)
        T[f"pct_primary_{test}"] = T.motif_id.map(x["TP%"])
        T[f"pct_control_{test}"] = T.motif_id.map(x["FP%"])
    q = T[[f"q_{t}" for t, _, _ in TESTS]]
    T["n_tests"] = (q < Q_CUT).sum(axis=1)
    T["enriched_new"] = (T.q_new_vs_otherTEs < Q_CUT) & (T.q_new_vs_genome < Q_CUT)
    T["enriched_old_nogain"] = (T.q_old_nogain_vs_otherTEs < Q_CUT) & (T.q_old_nogain_vs_genome < Q_CUT)
    h = H[H.group == main]
    T[f"sites_on_{main}"] = T.motif_id.map(h.groupby("motif_id").apply(
        lambda g: "; ".join(f"{a}-{b} ({s}, {r})" for a, b, s, r in zip(g.start, g.stop, g.strand, g.region)),
        include_groups=False)).fillna("")
    T[f"n_sites_first{END_BP}bp_{main}"] = T.motif_id.map(h[h.start <= END_BP].groupby("motif_id").size()) \
        .fillna(0).astype(int)
    e = E[E.group == main].set_index("motif_id")
    T[f"P_BH_vs_shuffled_{main}"] = T.motif_id.map(e.P_BH)
    T[f"P_BH_vs_shuffled_first{END_BP}bp_{main}"] = T.motif_id.map(e.P_BH_5p)
    hn = H[H.group.isin(n_new.index)]
    T["n_new_groups_with_site"] = T.motif_id.map(hn.groupby("motif_id").group.nunique()).fillna(0).astype(int)
    T[f"n_new_groups_with_site_first{END_BP}bp"] = T.motif_id.map(
        hn[hn.start <= END_BP].groupby("motif_id").group.nunique()).fillna(0).astype(int)
    T["n_new_groups"] = len(n_new)
    T = T.sort_values(["enriched_new", f"n_sites_first{END_BP}bp_{main}", "n_tests", "q_new_vs_otherTEs"],
                      ascending=[False, False, False, True])
    T.to_csv(TABLE_F, sep="\t", index=False, float_format="%.4g")
    print(f"\nnew-insertion groups (copies after collapsing): {n_new.to_dict()}; main group {main}")
    print(f"motifs enriched (q < {Q_CUT}) in >= 1 test: {len(T)}; in both new-insertion tests: "
          f"{int(T.enriched_new.sum())}; of these with a site in the first {END_BP} bp of {main}: "
          f"{int((T.enriched_new & (T[f'n_sites_first{END_BP}bp_{main}'] > 0)).sum())}")
    print(T[T.enriched_new & (T[f"n_sites_first{END_BP}bp_{main}"] > 0)]
          [["motif_id", "TF", "TF_class", f"sites_on_{main}", f"P_BH_vs_shuffled_first{END_BP}bp_{main}"]]
          .to_string(index=False))
    print(f"-> {TABLE_F}")


def main():
    os.makedirs(L.OUT, exist_ok=True)
    if "--table-only" not in sys.argv:
        for f in (NEW_FA, FLANK_SITES, L.PARENT_FA, L.JASPAR, L.GROUP_FA):
            if not os.path.exists(f):
                raise SystemExit(f"missing input: {f}")
        tmp = tempfile.mkdtemp(prefix="motif02_")
        try:
            run_sea(tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    final_table()


if __name__ == "__main__":
    main()
