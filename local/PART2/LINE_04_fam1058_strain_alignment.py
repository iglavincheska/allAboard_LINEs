#!/usr/bin/env python3
"""fam_1058: the IPO323 source copy aligned with one full-length copy from each of 3D7, IR01_26b and IR01_48b.
Source tables for Supplementary Fig 7.

Reference  one of the three identical IPO323 WT parent source copies of the transposed fam_1058 (REF_COPY, sense).
           ORF1 / ORF2 = ATG ORFs of the reference (ORF2 = the longest, carrying RT + EN; ORF1 = the longest ATG ORF
           >= ORF1_MIN_AA upstream of ORF2, same strand/sense); RT / EN = hmmsearch (Pfam RVT_1, ERT; GA cut-off)
           domain envelope on the ORF2 protein, converted to nt.
Copies     blastn of the reference against each parental genome; HSPs on the same contig within LOCUS_GAP bp = one
           locus; full-length = >= MIN_QCOV of the reference covered. Per strain (COPY_RULE):
             "orf"      most intact ORFs: RT + EN in one ORF first, then the longest ATG ORF, then identity (3D7)
             "identity" highest identity to the reference (IR01_26b, IR01_48b)
           A strain can be listed with both rules; one row per chosen copy.
           The copy is cut from the genome (locus span + FLANK_PAD bp, trimmed to the aligned span) in the reference
           orientation.
Alignment  mafft (--auto) of the reference + the 3 copies; every copy is read against the reference column by column.
Mutations  per nucleotide difference to the reference (no gap): region (ORF1, ORF2, ORF1+2 overlap, non-coding); in
           an ORF, the reference codon vs the copy codon at the same alignment columns (codons with a gap are left to
           the indel table): synonymous, non-synonymous, or premature stop (copy codon = stop, reference not).
           In the ORF1/ORF2 overlap the ORF2 frame is used. RIP-like = C->T with the reference C followed by A (CpA)
           or G->A with the reference G preceded by T (TpG, the CpA on the other strand).
Indels     gap runs in the alignment (reference or copy), length, frameshift (length not a multiple of 3, in an ORF).
Own ORFs   ATG ORFs >= OWN_ORF_MIN_AA (sense) of each copy, with RT / EN hits, mapped to reference coordinates
           (ATG and stop positions).
Inputs     data/00_genomes/post_evol_assemblies/ragtag/<strain>_WT_parent.clean.fasta, WP2/RVT_1.hmm, WP2/ERT.hmm
Outputs    local/out/LINEs/fam1058_strains/
             fam1058_strains_alignment.fa    the mafft alignment
             fam1058_strains_copies.tsv      selected copy per strain: locus, identity, coverage, rule, longest ORF,
                                             RT/EN, mutation counts per class, indels, RIP-like count and %
             fam1058_strains_candidates.tsv  all full-length loci per strain with the ranking columns
             fam1058_strains_reference.tsv   reference features (ORF1, ORF2, RT, EN; nt, 1-based, reference coords)
             fam1058_strains_mutations.tsv   one row per substitution
             fam1058_strains_indels.tsv      one row per indel
             fam1058_strains_orfs.tsv        own ORFs of every copy (incl. the reference) in reference coordinates
Needs on PATH: blastn, mafft, hmmsearch.
Run: python LINE_04_fam1058_strain_alignment.py
"""
import os
import re
import shutil
import subprocess
import tempfile
import numpy as np
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT_DIR = os.path.join(LOCAL_OUT, "LINEs", "fam1058_strains")
GENOME = f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/{{}}_WT_parent.clean.fasta"
HMMS = {"RT": f"{WP2}/RVT_1.hmm", "EN": f"{WP2}/ERT.hmm"}

REF_STRAIN = "IPO323"
REF_COPY = ("14_RagTag", 591206, 596796, "+")   # one of the three identical source copies (present in +dim2 too)
STRAINS = [("3D7", "orf"), ("IR0126B", "identity"), ("IR0148B", "identity")]  # (strain, COPY_RULE); a strain
#   can be listed twice, e.g. ("3D7", "identity") as well, for one row per rule
RULE_LABEL = {"orf": "most intact ORFs", "identity": "highest identity"}   # added to the name of strains shown twice
DISPLAY = {"IPO323": "IPO323", "3D7": "3D7", "IR0126B": "IR01_26b", "IR0148B": "IR01_48b"}
MIN_QCOV = 0.95
LOCUS_GAP = 2000
FLANK_PAD = 50
ORF1_MIN_AA = 200
OWN_ORF_MIN_AA = 100
HMM_GA = True

STOPS = {"TAA", "TAG", "TGA"}
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def read_contig(path, name):
    seq, on = [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if on:
                    break
                on = line[1:].split()[0] == name
            elif on:
                seq.append(line.strip())
    if not seq:
        raise SystemExit(f"contig {name} not found in {path}")
    return "".join(seq).upper()


def revcomp(x):
    return x.translate(str.maketrans("ACGTN-", "TGCAN-"))[::-1]


def sense_orfs(seq, min_aa):
    out = []
    for fr in range(3):
        cod = [seq[i:i + 3] for i in range(fr, len(seq) - 2, 3)]
        atg = None
        for ci, c in enumerate(cod + ["TAA"]):
            if c in STOPS:
                if atg is not None and ci - atg >= min_aa:
                    nt = "".join(cod[atg:ci])
                    out.append({"frame": fr + 1, "start": fr + 3 * atg + 1, "end": fr + 3 * ci + (3 if ci < len(cod)
                                else 0), "aa": ci - atg, "has_stop": ci < len(cod),
                                "protein": "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))})
                atg = None
            elif c == "ATG" and atg is None:
                atg = ci
    return out


def hmm_domains(prots):
    """prots: {id: protein}; returns {id: {"RT": (aa_from, aa_to) or None, "EN": ...}} (best domain envelope)."""
    res = {k: {"RT": None, "EN": None} for k in prots}
    if not prots:
        return res
    with tempfile.TemporaryDirectory() as td:
        pf = os.path.join(td, "p.fa")
        with open(pf, "w") as fh:
            for k, p in prots.items():
                fh.write(f">{k}\n{p.replace('*', '')}\n")
        for dom, hmm in HMMS.items():
            if not os.path.exists(hmm):
                print(f"  WARNING: {hmm} not found, no {dom} annotation")
                continue
            tb = os.path.join(td, f"{dom}.dom")
            cut = ["--cut_ga"] if HMM_GA else ["-E", "1e-5"]
            subprocess.run(["hmmsearch", "--domtblout", tb, "--noali", "-o", os.devnull, *cut, hmm, pf], check=True)
            best = {}
            for line in open(tb):
                if line.startswith("#"):
                    continue
                f = line.split()
                k, score, a, b = f[0], float(f[13]), int(f[19]), int(f[20])
                if k not in best or score > best[k][0]:
                    best[k] = (score, a, b)
            for k, (_, a, b) in best.items():
                res[k][dom] = (a, b)
    return res


def blast_loci(ref_fa, genome):
    cols = "sseqid sstart send pident length qstart qend sstrand".split()
    r = subprocess.run(["blastn", "-query", ref_fa, "-subject", genome, "-evalue", "1e-50", "-max_hsps", "1000",
                        "-outfmt", "6 " + " ".join(cols)], check=True, capture_output=True, text=True)
    d = pd.read_csv(pd.io.common.StringIO(r.stdout), sep="\t", header=None, names=cols)
    d["lo"], d["hi"] = d[["sstart", "send"]].min(axis=1), d[["sstart", "send"]].max(axis=1)
    loci = []
    for (s, strand), g in d.sort_values("lo").groupby(["sseqid", "sstrand"]):
        cur = None
        for _, h in g.iterrows():
            if cur is None or h.lo - cur["end"] > LOCUS_GAP:
                cur = {"contig": s, "strand": "+" if strand == "plus" else "-", "start": h.lo, "end": h.hi, "h": []}
                loci.append(cur)
            cur["end"] = max(cur["end"], h.hi)
            cur["h"].append(h)
    return loci


def run_mafft(recs):
    with tempfile.TemporaryDirectory() as td:
        f = os.path.join(td, "in.fa")
        with open(f, "w") as fh:
            for k, s in recs.items():
                fh.write(f">{k}\n{s}\n")
        r = subprocess.run(["mafft", "--auto", "--quiet", f], check=True, capture_output=True, text=True)
    aln, k = {}, None
    for line in r.stdout.splitlines():
        if line.startswith(">"):
            k = line[1:].strip()
            aln[k] = []
        else:
            aln[k].append(line.strip().upper())
    return {k: "".join(v) for k, v in aln.items()}


def reference_features(ref):
    """ORF1 / ORF2 (+ RT / EN) of the reference copy; returns a DataFrame (feature, start, end, frame, aa, in)."""
    rorfs = sense_orfs(ref, OWN_ORF_MIN_AA)
    rdom = hmm_domains({f"o{i}": o["protein"] for i, o in enumerate(rorfs)})
    for i, o in enumerate(rorfs):
        o.update(rdom[f"o{i}"])
    with_both = [o for o in rorfs if o["RT"] and o["EN"]]
    orf2 = max(with_both or rorfs, key=lambda o: o["aa"])
    up = [o for o in rorfs if o["start"] < orf2["start"] and o["aa"] >= ORF1_MIN_AA and o is not orf2]
    orf1 = max(up, key=lambda o: o["aa"]) if up else None
    feats = []
    for name, o in (("ORF1", orf1), ("ORF2", orf2)):
        if o is None:
            print(f"  WARNING: no {name} in the reference")
            continue
        feats.append({"feature": name, "start": o["start"], "end": o["end"], "frame": o["frame"], "aa": o["aa"]})
        for dom in ("RT", "EN"):
            if o.get(dom):
                a, b = o[dom]
                feats.append({"feature": dom, "start": o["start"] + 3 * (a - 1), "end": o["start"] + 3 * b - 1,
                              "frame": o["frame"], "aa": b - a + 1, "in": name})
    ref_feats = pd.DataFrame(feats)
    return ref_feats


def align_classify(seqs, ref_id, ref_feats, aln_path):
    """mafft alignment of seqs (reference first) trimmed to the reference; substitutions, indels and own ORFs of
    every copy vs the reference (see the module docstring). Writes the alignment to aln_path; returns M, I, O."""
    aln = run_mafft(seqs)
    r_al = aln[ref_id]
    cols = [i for i, ch in enumerate(r_al) if ch != "-"]
    a0, a1 = cols[0], cols[-1] + 1
    aln = {k: v[a0:a1] for k, v in aln.items()}
    r_al = aln[ref_id]
    with open(aln_path, "w") as fh:
        for k, v in aln.items():
            fh.write(f">{k}\n{v}\n")
    refpos = np.cumsum([ch != "-" for ch in r_al])          # 1-based reference position at / before each column

    def region(p):
        r = [f["feature"] for _, f in ref_feats.iterrows() if f["feature"] in ("ORF1", "ORF2") and
             f["start"] <= p <= f["end"]]
        return "+".join(r) if r else "non-coding"

    orf_frames = {f["feature"]: (f["start"], f["end"]) for _, f in ref_feats.iterrows()
                  if f["feature"] in ("ORF1", "ORF2")}
    col_of = {p: i for i, p in enumerate(refpos) if r_al[i] != "-"}   # reference position -> alignment column
    muts, indels, own = [], [], []
    for cid, q_al in aln.items():
        name = cid.split("|")[0]
        if cid != ref_id:
            for i, (rb, qb) in enumerate(zip(r_al, q_al)):
                if rb == "-" or qb == "-" or rb == qb or qb == "N":
                    continue
                p = int(refpos[i])
                reg = region(p)
                orf = "ORF2" if "ORF2" in reg else ("ORF1" if "ORF1" in reg else None)
                cls, rc, qc, raa, qaa = "non-coding", "", "", "", ""
                if orf:
                    st = orf_frames[orf][0]
                    cs = st + 3 * ((p - st) // 3)
                    ci = [col_of.get(cs + k) for k in range(3)]
                    rc = "".join(r_al[x] for x in ci if x is not None)
                    qc = "".join(q_al[x] for x in ci if x is not None)
                    if len(rc) == 3 and "-" not in qc and "N" not in qc:
                        raa, qaa = CODON.get(rc, "X"), CODON.get(qc, "X")
                        cls = ("synonymous" if raa == qaa else "premature stop" if qaa == "*" and raa != "*"
                               else "non-synonymous")
                    else:
                        cls = "codon with indel"
                prev = r_al[:i].replace("-", "")[-1:] or ""
                nxt = r_al[i + 1:].replace("-", "")[:1] or ""
                rip = (rb == "C" and qb == "T" and nxt == "A") or (rb == "G" and qb == "A" and prev == "T")
                muts.append({"copy": cid, "strain": name, "ref_pos": p, "ref": rb, "alt": qb, "region": reg,
                             "orf_frame": orf or "", "class": cls, "ref_codon": rc, "alt_codon": qc,
                             "ref_aa": raa, "alt_aa": qaa, "RIP_like": rip})
            i = 0
            while i < len(r_al):
                kind = "deletion" if q_al[i] == "-" and r_al[i] != "-" else (
                    "insertion" if r_al[i] == "-" and q_al[i] != "-" else None)
                if kind is None:
                    i += 1
                    continue
                j = i
                while j < len(r_al) and ((kind == "deletion" and q_al[j] == "-" and r_al[j] != "-") or
                                         (kind == "insertion" and r_al[j] == "-" and q_al[j] != "-")):
                    j += 1
                p = int(refpos[i]) if kind == "deletion" else int(refpos[i - 1]) if i else 0
                reg = region(max(p, 1))
                indels.append({"copy": cid, "strain": name, "ref_pos": p, "type": kind, "length": j - i,
                               "region": reg, "frameshift": reg != "non-coding" and (j - i) % 3 != 0})
                i = j
        # own ORFs in reference coordinates
        qs = q_al.replace("-", "")
        qcols = [k for k, ch in enumerate(q_al) if ch != "-"]
        orfs = sense_orfs(qs, OWN_ORF_MIN_AA)
        dm = hmm_domains({f"o{k}": o["protein"] for k, o in enumerate(orfs)})
        for k, o in enumerate(orfs):
            def to_ref(x):
                return int(refpos[qcols[min(max(x, 1), len(qcols)) - 1]])
            row = {"copy": cid, "strain": name, "frame": o["frame"], "aa": o["aa"], "has_stop": o["has_stop"],
                   "ATG_ref_pos": to_ref(o["start"]), "stop_ref_pos": to_ref(o["end"]) if o["has_stop"] else np.nan,
                   "end_ref_pos": to_ref(o["end"])}
            for d_ in ("RT", "EN"):
                h = dm[f"o{k}"][d_]
                row[f"{d_}_ref_start"] = to_ref(o["start"] + 3 * (h[0] - 1)) if h else np.nan
                row[f"{d_}_ref_end"] = to_ref(o["start"] + 3 * h[1] - 1) if h else np.nan
            own.append(row)
    M, I, O = pd.DataFrame(muts), pd.DataFrame(indels), pd.DataFrame(own)
    return M, I, O


def main():
    for tool in ("blastn", "mafft", "hmmsearch"):
        if shutil.which(tool) is None:
            raise SystemExit(f"{tool} not on PATH")
    os.makedirs(OUT_DIR, exist_ok=True)
    c, s0, e0, st0 = REF_COPY
    ref = read_contig(GENOME.format(REF_STRAIN), c)[s0 - 1:e0]
    ref = ref if st0 == "+" else revcomp(ref)
    ref_id = f"{REF_STRAIN}|{c}:{s0}-{e0}"
    td = tempfile.mkdtemp()
    ref_fa = os.path.join(td, "ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(f">ref\n{ref}\n")

    ref_feats = reference_features(ref)
    ref_feats.to_csv(os.path.join(OUT_DIR, "fam1058_strains_reference.tsv"), sep="\t", index=False)
    print(ref_feats.to_string(index=False))

    # candidate copies per strain
    seqs, cands, chosen = {ref_id: ref}, [], {}
    for strain, rule in STRAINS:
        gpath = GENOME.format(strain)
        loci = blast_loci(ref_fa, gpath)
        contigs = {}
        rows = []
        for L in loci:
            cov = np.zeros(len(ref), bool)
            for h in L["h"]:
                cov[h.qstart - 1:h.qend] = True
            if cov.mean() < MIN_QCOV:
                continue
            pid = np.average([h.pident for h in L["h"]], weights=[h.length for h in L["h"]])
            if L["contig"] not in contigs:
                contigs[L["contig"]] = read_contig(gpath, L["contig"])
            s = contigs[L["contig"]][L["start"] - 1:L["end"]]
            s = s if L["strand"] == "+" else revcomp(s)
            orfs = sense_orfs(s, OWN_ORF_MIN_AA)
            longest = max(orfs, key=lambda o: o["aa"]) if orfs else None
            rows.append({"strain": strain, "contig": L["contig"], "start": L["start"], "end": L["end"],
                         "strand": L["strand"], "qcov": round(100 * cov.mean(), 1), "identity": round(pid, 2),
                         "longest_ORF_aa": longest["aa"] if longest else 0, "seq": s,
                         "longest_protein": longest["protein"] if longest else ""})
        cd = pd.DataFrame(rows)
        dom = hmm_domains({f"c{i}": p for i, p in enumerate(cd.longest_protein) if p})
        cd["RT_EN_longest_ORF"] = [bool(dom.get(f"c{i}", {}).get("RT") and dom.get(f"c{i}", {}).get("EN"))
                                   for i in range(len(cd))]
        key = ["RT_EN_longest_ORF", "longest_ORF_aa", "identity"] if rule == "orf" else ["identity", "qcov"]
        cd = cd.sort_values(key, ascending=False).reset_index(drop=True)
        cd["rank"] = np.arange(1, len(cd) + 1)
        cd["rule"] = rule
        cands.append(cd.drop(columns=["seq", "longest_protein"]))
        b = cd.iloc[0]
        cid = f"{strain}|{b.contig}:{b.start}-{b.end}({b.strand})"
        if cid in chosen:                                   # the same locus chosen by two rules
            chosen[cid]["rule"] += f"+{rule}"
            print(f"{strain}: {rule} picks the same copy as {chosen[cid]['rule'].split('+')[0]}")
            continue
        seqs[cid] = b.seq
        chosen[cid] = dict(b.drop(["seq", "longest_protein"]))
        print(f"{strain}: {len(cd)} full-length loci; chosen ({rule}) {cid}, identity {b.identity}, "
              f"longest ORF {b.longest_ORF_aa} aa, RT+EN {b.RT_EN_longest_ORF}")
    pd.concat(cands).drop_duplicates(["strain", "contig", "start", "end", "rule"]).to_csv(os.path.join(OUT_DIR, "fam1058_strains_candidates.tsv"), sep="\t", index=False)
    shutil.rmtree(td, ignore_errors=True)

    M, I, O = align_classify(seqs, ref_id, ref_feats, os.path.join(OUT_DIR, "fam1058_strains_alignment.fa"))
    M.to_csv(os.path.join(OUT_DIR, "fam1058_strains_mutations.tsv"), sep="\t", index=False)
    I.to_csv(os.path.join(OUT_DIR, "fam1058_strains_indels.tsv"), sep="\t", index=False)
    O.to_csv(os.path.join(OUT_DIR, "fam1058_strains_orfs.tsv"), sep="\t", index=False)

    rows = [{"copy": ref_id, "strain": REF_STRAIN, "display": DISPLAY[REF_STRAIN], "rule": "reference",
             "length": len(ref)}]
    for cid, b in chosen.items():
        m = M[M["copy"] == cid] if len(M) else M
        ind = I[I["copy"] == cid] if len(I) else I
        twice = sum(st == b["strain"] for st, _ in STRAINS) > 1
        disp = DISPLAY[b["strain"]] + (f" ({' / '.join(RULE_LABEL[x] for x in b['rule'].split('+'))})" if twice
                                       else "")
        r = {"copy": cid, "display": disp, **{k: b[k] for k in
             ("strain", "contig", "start", "end", "strand", "qcov", "identity", "longest_ORF_aa",
              "RT_EN_longest_ORF", "rule")}, "length": len(seqs[cid]), "substitutions": len(m)}
        for k in ("synonymous", "non-synonymous", "premature stop", "non-coding", "codon with indel"):
            r[f"n_{k.replace(' ', '_').replace('-', '_')}"] = int((m["class"] == k).sum()) if len(m) else 0
        r["n_indels"] = len(ind)
        r["n_frameshifts"] = int(ind.frameshift.sum()) if len(ind) else 0
        r["n_RIP_like"] = int(m.RIP_like.sum()) if len(m) else 0
        r["pct_RIP_like"] = 100 * r["n_RIP_like"] / len(m) if len(m) else np.nan
        rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(OUT_DIR, "fam1058_strains_copies.tsv"), sep="\t", index=False, float_format="%.4g")
    print(T.drop(columns=["copy"]).to_string(index=False))
    print(f"\nWrote {OUT_DIR}")


if __name__ == "__main__":
    main()
