#!/usr/bin/env python3
"""Build Supplementary Tables 4–10.

  4  fam_1058 copies in parent genomes and expressed IPO323 copies
  5  new insertions vs the TE library and genome
  6  pilot and passenger expression, methylation and mappability
  7  new WT SNPs and nearby genes
  8  new +dim2 SNPs and nearby genes
  9  genes at new TE insertions
  10 enriched transcription-factor motifs

Source data are written to figures/source_data_renumbered/F_STable<N>/; workbooks go to
figures/output_renumbered/. Tables 1–3 have separate scripts; tables 11–15 are generated elsewhere.

Usage: python SuppTables.py [--table 4|5|6|7|8|9|10]
WP2 root can be overridden with WP2_ROOT; FINAL/local/out with LOCAL_OUT.
FIGURE_INPUTS_ROOT selects prepared external table inputs.
"""
import os
import argparse
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style import STRAIN_LABELS                                   # strain display names

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
FIGURE_INPUTS = os.environ.get("FIGURE_INPUTS_ROOT", WP2)
FIGDIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(FIGDIR, "output_renumbered")
FILL_EMPTY = "NA"       # written into every empty cell of the workbooks (not of the source TSVs); None = leave blank

# ---------------------------------------------------------------------------------------------------------------
# source builders: return a DataFrame from local/out (only subsetting / counting)
# ---------------------------------------------------------------------------------------------------------------
def copy_from_local(fname):
    return lambda: pd.read_csv(os.path.join(LOCAL_OUT, fname), sep="\t")


# table -> {notes, parts: part -> (source builder, source-data file, sheet name, column renames, decimals)}
# Definitions retain their original keys until the final selection below.
TABLES = {}


# Parked (no number for now): sequence groups of the new IPO323 WT insertions (local/out/LINEs/LINE_group_table.tsv, LINE_02)
TABLES["groups"] = {
    "notes": [
        ("Insertions", "Unique new TE insertions of IPO323 WT (T27 populations + single colonies; TE_01_SV_TE.py), "
                       "one sequence per insertion (pbsv ALT, else TrEMOLO, else the duplicated reference segment)."),
        ("Groups", "Sequence groups = average-linkage clusters of the pairwise blastn identities with mean identity "
                   ">= 99 % (pairs aligned over >= 50 % of the shorter sequence). Singletons pooled in one row. "
                   "Families = TE-family annotation of the member insertions (count)."),
        ("Replicates", "Insertions present in each replicate (population or single colony of that replicate); an "
                       "insertion found in > 1 replicate is counted in each. pop / SC / both = found only in "
                       "populations / only in single colonies / in both."),
        ("Identity", "Within = median pairwise identity between members. Outside = median identity of members to "
                     "all non-members over the pairs that align (>= 50 % of the shorter sequence); % aligned = share "
                     "of member x non-member pairs that align."),
        ("Parent", "Closest match of the group consensus in the IPO323 WT parent assembly (megablast): overlapping "
                   "Earl Grey copy and its family, identity (%) and fraction of the consensus covered; full-length "
                   ">= 99 % loci = parental loci matching >= 95 % of the consensus at >= 99 % identity."),
        ("ORFs", "Longest ATG-initiated ORF per insertion (6 frames); RT (RVT_1) / EN (ERT) = hmmsearch hit in that "
                 "ORF (number of insertions).")],
    "parts": {
        "a": (copy_from_local("LINEs/LINE_group_table.tsv"), "SuppTable_groups.tsv", "sequence groups",
              {"seq_group": "group", "n_insertions": "insertions", "families": "families (insertions)",
               "pop": "pop only", "SC": "SC only", "pop_and_SC": "pop + SC",
               "replicates_active": "replicates", "identity_within_median": "identity within (median %)",
               "identity_outside_median": "identity outside (median %)",
               "outside_pct_aligned": "outside pairs aligned (%)", "length_median": "length median (bp)",
               "length_sd": "length SD (bp)", "parent_best_copy": "closest parental copy",
               "parent_best_family": "closest parental copy: family",
               "parent_best_identity": "closest parental copy: identity (%)",
               "parent_best_qcov": "closest parental copy: consensus covered",
               "parent_full_ge99": "parental loci full-length >= 99 %",
               "ORF_aa_median": "longest ORF median (aa)", "ORF_aa_max": "longest ORF max (aa)",
               "n_RT": "insertions with RT", "n_EN": "insertions with EN", "n_RT_and_EN": "insertions with RT + EN"},
              2)}}


# Former Table 3 (now 5): blastn of the new insertions against the IPO323 WT parent genome
# (local/out/LINEs/, LINE_01_insertions.py sections 8 / 8b / 8c)
S3_LINES = ["fam_1058", "fam_148", "fam_164", "fam_1222"]     # the four families of the new insertions
S3_NO_TE = "no TE annotation"
S3_PILOT = "1058"


def _s3_loci(x):
    """blastn HSPs -> unique parental loci: HSPs overlapping on the same chromosome are one locus (the rule of
    Supplementary Fig. 4f,g); the locus category = the most common category of its HSPs."""
    x = x.copy()
    x["a"], x["b"] = x[["sstart", "send"]].min(axis=1), x[["sstart", "send"]].max(axis=1)
    x["cat"] = np.where(x.te_family.fillna(S3_NO_TE).isin(S3_LINES), "in the four families", "outside")
    groups = []
    for _, d in x.sort_values(["sseqid", "a"]).groupby("sseqid"):
        cur, end = [], -1
        for r in d.itertuples():
            if cur and r.a > end:
                groups.append(cur)
                cur = []
            cur.append(r)
            end = max(end, r.b) if len(cur) > 1 else r.b
        if cur:
            groups.append(cur)
    return pd.Series([pd.Series([r.cat for r in rs]).mode().iloc[0] for rs in groups])


def s3_table():
    """ONE row per sequence group, answering the two questions of this table at once:
    - is the 3' tail shared with fam_1058 specific to these families? -> the genome columns: every parental locus
      the group's shared 3' tail hits, and how many of them are annotated as one of the four families;
    - is anything a closer relative of the passengers than the pilot? -> the TE-library columns: the group
      consensus against all 331 curated family consensuses, which families match and where fam_1058 ranks."""
    d = os.path.join(LOCAL_OUT, "LINEs")
    f_lib = os.path.join(d, "05.LINEs.1_group_consensus_vs_library.tsv")
    f_tail = os.path.join(d, "05.LINEs.1_3prime_control_genome_hits.tsv")
    if not os.path.exists(f_lib):
        print(f"  WARNING: {f_lib} not found (rerun LINE_01_insertions.py) -> Table 3 has no library columns")
    lib = pd.read_csv(f_lib, sep="\t") if os.path.exists(f_lib) else pd.DataFrame()
    tail = pd.read_csv(f_tail, sep="\t", dtype={"sseqid": str, "qseqid": str})
    tail["grp"] = tail.qseqid.str.split("_shared").str[0].str.replace(f"fam_{S3_PILOT}", "G_pilot", regex=False)
    pilot_grp = lib.loc[lib.query_family == f"fam_{S3_PILOT}", "qseqid"].unique() if len(lib) else []
    rows = []
    keys = (set(lib.qseqid) | set(tail.grp)) - ({"G_pilot"} if len(pilot_grp) else set())
    for g in sorted(keys, key=lambda x: (x in pilot_grp, x)):      # the pilot group last, as the contrast
        L = lib[lib.qseqid == g].sort_values("rank_for_the_group") if len(lib) else pd.DataFrame()
        t = tail[tail.grp == (("G_pilot" if g in pilot_grp else g))]
        r = {"seq_group": g + (" (pilot)" if g in pilot_grp else "")}
        if len(L):
            top, pil = L.iloc[0], L[L.library_family == f"fam_{S3_PILOT}"]
            out = L[~L.is_passenger_or_pilot.astype(bool)]
            r.update({"query_family": top.query_family, "consensus_bp": int(top.qlen),
                      "library_families": len(L), "best_family": top.library_family,
                      "best_identity": top.pident, "best_covered": top.consensus_covered_pct,
                      "pilot_rank": int(pil.rank_for_the_group.iloc[0]) if len(pil) else None,
                      "pilot_identity": pil.pident.iloc[0] if len(pil) else None,
                      "pilot_covered": pil.consensus_covered_pct.iloc[0] if len(pil) else None,
                      "pilot_region": (f"{int(pil.qstart.iloc[0])}-{int(pil.qend.iloc[0])}" if len(pil) else "-"),
                      "other_families": ", ".join(sorted(out.library_family)) if len(out) else "none"})
        if len(t):
            c = _s3_loci(t)
            r.update({"tail_loci": len(c), "tail_loci_in_the_four": int((c == "in the four families").sum()),
                      "tail_loci_outside": int((c == "outside").sum())})
        rows.append(r)
    out_t = pd.DataFrame(rows)
    c = _s3_loci(tail)
    out_t = pd.concat([out_t, pd.DataFrame([{"seq_group": "all queries (loci merged, not summed)",
                                             "library_families": lib.library_family.nunique() if len(lib) else None,
                                             "other_families": "none", "tail_loci": len(c),
                                             "tail_loci_in_the_four": int((c == "in the four families").sum()),
                                             "tail_loci_outside": int((c == "outside").sum())}])],
                      ignore_index=True)
    return out_t


S3_COLS = {"seq_group": "sequence group", "query_family": "family of its insertions",
           "consensus_bp": "consensus length (bp)",
           "library_families": "TE library: families matched (of 331)",
           "best_family": "TE library: closest family", "best_identity": "closest family: identity (%)",
           "best_covered": "closest family: consensus covered (%)",
           "pilot_rank": "fam_1058: rank among the matched families",
           "pilot_identity": "fam_1058: identity (%)", "pilot_covered": "fam_1058: consensus covered (%)",
           "pilot_region": "fam_1058: region of the consensus that matches",
           "other_families": "TE library: families outside fam_148 / 164 / 1222 / 1058",
           "tail_loci": "genome: loci hit by the shared 3' tail",
           "tail_loci_in_the_four": "of these, annotated as one of the four families",
           "tail_loci_outside": "of these, annotated as another TE or none"}
TABLES[3] = {
    "title": "Supplementary Table 5. The new IPO323 WT insertions against the TE library and the parent genome.",
    "notes": [
        ("What the table shows", "Two blastn searches per sequence group of the new IPO323 WT insertions, each "
                                 "answering one question. TE library: is anything a closer relative of these "
                                 "elements than fam_1058? Genome: is the 3' tail they share with fam_1058 found "
                                 "anywhere other than the four families?"),
        ("TE library", "The group consensus against all 331 curated Z. tritici TE family consensuses "
                       "(ZymTri_2023.manCurTE.v1_0), best HSP per family, families ranked by bit score. Only four "
                       "families match any passenger group: its own, the other two passenger families and "
                       "fam_1058 - which always ranks last and aligns only to the 3' end of the consensus. The "
                       "fam_1058 group is included as the contrast: it matches fam_1058 over its full length."),
        ("Genome", "The 3' tail shared with fam_1058 (the fam_1058 3' end and the matching part of each group "
                   "consensus) against the IPO323 WT-parent assembly. Hits overlapping on the same chromosome are "
                   "merged into one locus, and each locus is assigned to the Earl Grey annotation it overlaps. "
                   "The queries are pieces of the same tail and hit the same loci over and over, so the rows must "
                   "not be added up: the last row merges all queries into one set of loci."),
        ("Cut-offs", "blastn, >= 50 bp aligned, E <= 1e-5; the lowest identity that passes is ~70 %."),
        ("Loci outside the four families", "Of the 412 loci the tail hits, 2 are annotated as another family. One "
                                           "of them, 12_RagTag:22325-23169, is a 1,682 bp copy annotated fam_605 "
                                           "that abuts a fam_1222 annotation and carries the tail itself: a "
                                           "passenger-like element inside a longer annotation. The library "
                                           "columns show that fam_605 is not among the families these "
                                           "consensuses match at all.")],
    "parts": {
        "a": (s3_table, "F_STable5_insertions_vs_TE_library_and_genome.tsv", "blastn", S3_COLS, 2)}}


# Former Table 4 (still 4): fam_1058 copies and autonomous ("engine") features per genome
# (local/out/TE/fam1058_parents/, LINE_03_fam1058_engines_parents.py)
S4_DIR = "TE/fam1058_parents"
S4_PARENTS = ["IPO323 WT parent", "3D7 WT parent", "IR0126B WT parent", "IR0148B WT parent"]
S4_LABELS = {"3D7 WT parent": "ST99CH_3D7 WT parent", "IR0126B WT parent": "IR01_26b WT parent",
             "IR0148B WT parent": "IR01_48b WT parent"}


def s4_genomes():
    """fam_1058 in the four WT parental assemblies, in the order of S4_PARENTS (LINE_03 per-genome table; the
    pangenome references of the earlier version are no longer tabulated)."""
    t = pd.read_csv(os.path.join(LOCAL_OUT, S4_DIR, "fam1058_engines_per_genome.tsv"), sep="\t")
    t = t[t.genome.isin(S4_PARENTS)].copy()
    t["genome"] = t.genome.map(lambda x: S4_LABELS.get(x, x))
    t = t.set_index("genome").reindex([S4_LABELS.get(x, x) for x in S4_PARENTS]).reset_index()
    return t[list(S4_A_COLS)]




def s4_expressed_copies():
    """fam_1058 copies of the IPO323 WT parent expressed in WT or +dim2 (RNA_02 copy table, TElocal CPM), with the
    per-copy features of LINE_03 (matched by the largest overlap on the same contig)."""
    t = pd.read_csv(os.path.join(LOCAL_OUT, "RNA", "IPO323_TE_copies_expression.tsv"), sep="\t", dtype={"family": str})
    t = t[t.family == "1058"].copy()
    cw = [f"cpm_WT_R{i}" for i in (1, 2, 3)]
    cd = [f"cpm_+dim2_R{i}" for i in (1, 2, 3)]
    t["expressed_WT"], t["expressed_dim2"] = t.expressed_WT.astype(bool), t.expressed_dim2.astype(bool)   # RNA_02
    t = t[t.expressed_WT | t.expressed_dim2].copy()
    t["CPM_WT_mean"], t["CPM_dim2_mean"] = t[cw].mean(axis=1), t[cd].mean(axis=1)
    bed = os.path.join(FIGURE_INPUTS, "dim2_absent.bed")         # copies absent from the +dim2 genome
    if "FIGURE_INPUTS_ROOT" in os.environ and not os.path.isfile(bed):
        raise FileNotFoundError(f"Missing prepared +dim2 deletion intervals: {bed}")
    absent = pd.read_csv(bed, sep="\t", header=None, usecols=[0, 1, 2]) if os.path.exists(bed) else pd.DataFrame()
    t["deleted_in_dim2"] = [any((b[0] == r.Chr) and (b[1] < r.End) and (b[2] >= r.Start) for b in absent.values)
                            for _, r in t.iterrows()]
    c = pd.read_csv(os.path.join(LOCAL_OUT, S4_DIR, "fam1058_engines_copies.tsv"), sep="\t")
    c = c[c.genome == "IPO323 WT parent"].copy()
    loc = c["copy"].str.extract(r"^(.+):(\d+)-(\d+)")
    c["chr"], c["s"], c["e"] = loc[0], loc[1].astype(int), loc[2].astype(int)
    keep = ["copy", "length", "identity_to_active", "active_coverage", "longest_ORF_aa", "RT_EN_same_ORF",
            "YxDD_in_RT_ORF", "has_ORF1", "ORF1_aa", "three_prime_match", "ORF_status", "ORF2_full_length",
            "potentially_active", "ORF1_ATG", "ORF1_stop", "ORF2_ATG", "ORF2_stop", "ORF1_ORF2_junction"]
    rows = []
    for _, r in t.iterrows():
        x = c[c.chr == r.Chr]
        ov = (x.e.clip(upper=r.End) - x.s.clip(lower=r.Start)).clip(lower=0)
        m = x.loc[ov.idxmax()] if len(x) and ov.max() > 0 else None
        row = {"copy": r["copy"], "locus": f"{r.Chr}:{r.Start}-{r.End}",
               **({f"TE03_{k}" if k == "copy" else k: m[k] for k in keep} if m is not None else {}),
               "deleted_in_dim2": r.deleted_in_dim2, "expressed_WT": r.expressed_WT,
               "expressed_dim2": r.expressed_dim2, "CPM_WT_mean": r.CPM_WT_mean, "CPM_dim2_mean": r.CPM_dim2_mean}
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["expressed_dim2", "CPM_WT_mean"], ascending=[True, False])


S4_A_COLS = {"genome": "genome", "fam1058_copies": "fam_1058 copies",
            "full_length_copies": "full-length fam_1058 copies",
            "ORF1_intact": "copies with an intact ORF1",
            "ORF2_intact": "copies with an intact ORF2 (RT + EN, full length)",
            "ORF1_ORF2_intact": "copies with both ORFs intact",
            "partner_copies_148_164_1222": "fam_148 / 164 / 1222 copies"}
S4_B_COLS = {"copy": "copy (RNA-seq)", "locus": "locus", "TE03_copy": "copy (LINE_03, merged fragments)",
            "length": "length (bp)", "identity_to_active": "identity to the active copy (%)",
            "active_coverage": "active copy covered", "longest_ORF_aa": "longest ORF (aa)",
            "RT_EN_same_ORF": "RT + EN in one ORF", "YxDD_in_RT_ORF": "YxDD motif", "has_ORF1": "ORF1",
            "ORF1_aa": "ORF1 (aa)", "three_prime_match": "3' end matches fam_148 / 164 / 1222",
            "ORF_status": "ORF status", "ORF2_full_length": "ORF2 >= 90 % of the active ORF2",
            "potentially_active": "potentially active", "ORF1_ATG": "ORF1 start site", "ORF1_stop": "ORF1 stop site",
            "ORF2_ATG": "ORF2 start site", "ORF2_stop": "ORF2 stop site", "ORF1_ORF2_junction": "ORF1/ORF2 junction",
            "deleted_in_dim2": "absent from the +dim2 genome",
            "expressed_WT": "expressed in WT", "expressed_dim2": "expressed in +dim2",
            "CPM_WT_mean": "CPM WT (mean)", "CPM_dim2_mean": "CPM +dim2 (mean)"}
TABLES[4] = {
    "notes": [
        ("Genomes", "The four WT parental assemblies of this study (PacBio HiFi, RagTag-scaffolded) with their Earl "
                    "Grey TE annotations."),
        ("Copies", "fam_1058 = Earl Grey ZYMTRI_2023_FAMILY_1058 annotations; fragments on the same strand <= 200 bp "
                   "apart joined; each copy in its sense orientation."),
        ("ORF1", "a: copies with a sense ATG ORF >= 90 % of the active ORF1 (>= 352 aa) and a blastp hit (E <= 1e-5) "
                 "to the active ORF1 protein, whether or not the copy has an RT + EN ORF."),
        ("Full length", "Copy covering >= 90 % of the active copy (blastn; the active copy is 5608 bp). Truncation "
                        "is therefore not what distinguishes the backgrounds: every parent has full-length copies."),
        ("Intact ORF1", "Sense ATG ORF >= 90 % of the active ORF1 (>= 352 of 391 aa) with a blastp hit (E <= 1e-5) to "
                        "the active ORF1 protein: no premature stop codon in ORF1."),
        ("Intact ORF2", "One sense ATG ORF (>= 100 aa) with both an RT (Pfam RVT_1) and an EN (ERT) hmmsearch hit "
                        "(GA cut-off) that is >= 90 % of the active ORF2 (>= 973 of 1081 aa): no premature stop "
                        "codon in ORF2. A truncated RT + EN ORF keeps the EN and RT domains but loses the C-terminal "
                        "part of ORF2."),
        ("Both ORFs intact", "Intact ORF1 and intact ORF2 in the SAME copy. Only these copies encode the full set of "
                             "proteins; the other columns count copies that are intact in one ORF only."),
        ("Codon sites / other features", "b and the per-copy table (fam1058_engines_copies.tsv) also carry the start "
                                         "and stop codons of both ORFs, the ORF1/ORF2 junction (ATGTTAG, where the "
                                         "ORF2 ATG overlaps the ORF1 stop), the YxDD motif of the RT, the 3' match "
                                         "and the 'potentially active' flag (= both ORFs intact + YxDD + 3' match + "
                                         "complete N-terminus)."),
        ("3' match", "fam_148 / 164 / 1222 = the non-autonomous families that share the fam_1058 3' end and are "
                     "mobilised in trans; they are present in every parent, so the limiting factor is the pilot. "
                     "b: the copy's last 200 bp align (same orientation, >= 50 bp, >= 70 % identity) to such a copy."),
        ("Active copy", "Reference for every comparison: the fam_1058 copy that transposed in IPO323 WT (sense; "
                        "ORF1 391 aa at 966-2141, ORF2 1081 aa at 2135-5380). Identity / coverage = best blastn HSP "
                        "to it."),
        ("b", "fam_1058 copies of the IPO323 WT parent expressed in WT or +dim2 (>= 1 CPM in >= 2 of 3 replicates, "
              "TElocal multi-mapping counts; RNA_02), with the per-copy features of a (LINE_03 copy with the largest "
              "overlap). The copy absent from the +dim2 genome (6_RagTag:455488-461077) is one of the three "
              "identical source copies; its +dim2 reads are reads of the two other identical copies.")],
    "title": "Supplementary Table 4. fam_1058 copies and their coding capacity in the four WT parental assemblies.",
    "parts": {
        "a": (s4_genomes, "F_STable4a_parents.tsv", "a parents", S4_A_COLS, 0),
        "b": (s4_expressed_copies, "F_STable4b_IPO323_expressed_copies.tsv", "b IPO323 expressed copies",
              S4_B_COLS, 2)}}


# Former Table 5 (now 6): pilot / passenger expression and 5mC in the IPO323 parents
# (RNA_02 copy table, RNA_03 TPM table, RNA_07 TEcount family-level DESeq2)
S5_MAP_K = 150                         # mappability: k-mer length of the MAP_01 track
S5_ROWS = [("pilot (fam_1058)", ["1058"], "pilot", "grouped"),
           ("passenger (fam_148 + 164 + 1222)", ["148", "164", "1222"], "passenger", "grouped"),
           ("  fam_148", ["148"], "ZYMTRI_2023_FAMILY_148", "family"),
           ("  fam_164", ["164"], "ZYMTRI_2023_FAMILY_164", "family"),
           ("  fam_1222", ["1222"], "ZYMTRI_2023_FAMILY_1222", "family"),
           ("other TEs (reference)", None, "other_TEs", "grouped")]


def s5_pilot_passenger():
    rna = os.path.join(LOCAL_OUT, "RNA")
    t = pd.read_csv(os.path.join(rna, "IPO323_TE_copies_expression.tsv"), sep="\t", dtype={"family": str})
    tpm_all = pd.read_csv(os.path.join(rna, "IPO323_TPM_features.tsv"), sep="\t")
    tpm = tpm_all[tpm_all.type == "TE"].set_index("copy")
    t["TPM_WT"], t["TPM_dim2"] = t["copy"].map(tpm.TPM_WT_mean), t["copy"].map(tpm.TPM_dim2_mean)
    for g in ("WT", "dim2"):                       # expressed = RNA_02 expressed_WT / expressed_dim2
        t[f"expr_{g}"] = t[f"expressed_{g}"].astype(bool)
    km = os.path.join(LOCAL_OUT, "CHIP", f"kmer_mappability_IPO323_WT_parent_k{S5_MAP_K}.tsv")
    if os.path.exists(km):                 # % of the k-mers of a copy that occur once in the genome (MAP_01)
        k_ = pd.read_csv(km, sep="\t")
        k_ = k_[k_["type"] == "TE"].drop_duplicates("copy").set_index("copy")
        t["map_kmer"] = t["copy"].map(k_.pct_unique_kmer)
    else:
        print(f"  WARNING: {km} not found (run MAP_01_kmer_mappability.py) -> mappability columns empty")
        t["map_kmer"] = None
    de = pd.read_csv(os.path.join(rna, "deseq2_IPO323_dim2_vs_WT_parent_TEcount.tsv"), sep="\t")
    # family-level TPM from the TEcount quantification (RNA_05); TE family length = mean length of its copies
    ft = os.path.join(rna, "IPO323_TEcount_TPM.tsv")
    if os.path.exists(ft):
        f_ = pd.read_csv(ft, sep="\t")
        fam_tpm = f_[f_.type == "TE"].set_index("feature")
        gcol = {g: [c for c in fam_tpm.columns
                    if c.startswith("TPM_IPO323_") and ("dim2" in c) == (g == "dim2")] for g in ("WT", "dim2")}
    else:
        print(f"  WARNING: {ft} not found (run RNA_05_TEcount_TPM_IPO323.py) -> TPM columns empty")
        fam_tpm, gcol = None, {"WT": [], "dim2": []}
    fam_of = dict(zip(tpm_all.loc[tpm_all.type == "TE", "copy"],
                      tpm_all.loc[tpm_all.type == "TE", "feature"].str.split(":").str[2]))
    de = de.set_index(["run", "feature"])
    known = {f for _, fams, _, _ in S5_ROWS if fams for f in fams}
    rows = []
    for label, fams, feat, run in S5_ROWS:
        x = t[t.family.isin(fams)] if fams else t[~t.family.isin(known)]
        r = {"TEs": label, "copies": len(x)}
        mp = x.map_kmer.dropna()
        r.update({"map_copies": len(mp), "map_kmer_mean": mp.mean(), "map_kmer_median": mp.median()})
        nW = int(x.expr_WT.sum())                  # one denominator for both genotypes (as in Supp Fig 5c)
        fs = sorted({fam_of[c] for c in x["copy"] if c in fam_of})        # TEcount families of this row
        ftp = fam_tpm.reindex(fs).sum() if fam_tpm is not None else None
        for g in ("WT", "dim2"):
            e = x[x[f"expr_{g}"]]
            r[f"expressed_{g}"] = len(e)
            r[f"expressed_{g}_pct"] = 100 * len(e) / len(x) if len(x) else None
            r[f"TPM_{g}_family"] = ftp[gcol[g]].mean() if ftp is not None else None
            r[f"TPM_{g}_per_expressed"] = r[f"TPM_{g}_family"] / nW if nW else None
        m = x[x.delta5mC.notna()]
        ew = m[m.expr_WT]
        r.update({"copies_5mC": len(m), "meth_WT_mean": m.meth_WT.mean(), "meth_dim2_mean": m.meth_dim2.mean(),
                  "delta5mC_mean": m.delta5mC.mean(), "delta5mC_median": m.delta5mC.median(),
                  "copies_5mC_expressed_WT": len(ew), "delta5mC_expressed_WT_mean": ew.delta5mC.mean(),
                  "delta5mC_expressed_WT_median": ew.delta5mC.median()})
        d = de.loc[(run, feat)] if (run, feat) in de.index else None
        for k in ("baseMean", "log2FC", "log2FC_shrunk", "padj"):
            r[f"TEcount_{k}"] = None if d is None else d[k]
        rows.append(r)
    return pd.DataFrame(rows)


S5_COLS = {"TEs": "TEs", "copies": "copies",
           "map_copies": "copies with a mappability value",
           "map_kmer_mean": f"unique {S5_MAP_K}-mers per copy (mean %)",
           "map_kmer_median": f"unique {S5_MAP_K}-mers per copy (median %)",
           "expressed_WT": "expressed copies WT", "expressed_WT_pct": "expressed copies WT (%)",
           "expressed_dim2": "expressed copies +dim2", "expressed_dim2_pct": "expressed copies +dim2 (%)",
           "TPM_WT_family": "TPM WT (family level)", "TPM_dim2_family": "TPM +dim2 (family level)",
           "TPM_WT_per_expressed": "TPM WT per copy expressed in WT",
           "TPM_dim2_per_expressed": "TPM +dim2 per copy expressed in WT",
           "copies_5mC": "copies with 5mC data", "meth_WT_mean": "5mC WT (mean %)",
           "meth_dim2_mean": "5mC +dim2 (mean %)", "delta5mC_mean": "delta 5mC +dim2 - WT (mean % points)",
           "delta5mC_median": "delta 5mC +dim2 - WT (median % points)",
           "copies_5mC_expressed_WT": "copies expressed in WT with 5mC data",
           "delta5mC_expressed_WT_mean": "delta 5mC, copies expressed in WT (mean % points)",
           "delta5mC_expressed_WT_median": "delta 5mC, copies expressed in WT (median % points)",
           "TEcount_baseMean": "TEcount baseMean", "TEcount_log2FC": "TEcount log2FC +dim2 / WT (MLE)",
           "TEcount_log2FC_shrunk": "TEcount log2FC +dim2 / WT (ashr)", "TEcount_padj": "TEcount padj"}
TABLES[5] = {
    "notes": [
        ("Samples", "IPO323 WT parent (-dim2) and +dim2 parent, three RNA-seq replicates each; 5mC from the PacBio "
                    "parents (pb-CpG-tools), each copy on the IPO323 WT-parent assembly."),
        ("Rows", "Pilot = fam_1058 (autonomous LINE); passenger = fam_148, fam_164 and fam_1222 (non-autonomous, "
                 "sharing the fam_1058 3' end), in total and per family; other TEs = all remaining Earl Grey copies, "
                 "as reference."),
        ("Expressed", ">= 1 CPM in >= 2 of 3 replicates of that genotype (TElocal multi-mapping counts, CPM over all "
                      "genes + TE copies of the six parental samples; RNA_02). TPM = mean over the three replicates "
                      "(RNA_03), summarised over the copies expressed in that genotype."),
        ("5mC", "Mean CpG methylation per copy (copies with CpG data); delta = +dim2 - WT per copy, then mean / "
                "median over copies; also for the copies expressed in WT."),
        ("Mappability", f"Per copy, the % of its {S5_MAP_K}-mers that occur exactly once in the IPO323 WT-parent "
                        "assembly (MAP_01; Supp Fig 6a), averaged over the copies of the row. It does not depend "
                        "on expression, so it covers every copy. Low values mean reads cannot be assigned to one "
                        "copy: the pilot copies with both ORFs intact are three identical copies (~3 %), which is "
                        "why the pilot is also quantified at family level (TEcount)."),
        ("TEcount", "Family-level DESeq2 on TEcount (multi mode) counts, +dim2 vs WT, Wald test, log2FC shrunk with "
                    "ashr (RNA_07). Pilot, passenger and other TEs: the families summed into one feature; single "
                    "passenger families: run with each family as its own feature."),
        ("Copies", "The fam_1058 copy absent from the +dim2 genome (6_RagTag:455488-461077) is kept; its +dim2 reads "
                   "are reads of the two identical copies.")],
    "parts": {
        "a": (s5_pilot_passenger, "F_STable6_pilot_passenger.tsv", "pilot passenger", S5_COLS, 2)}}


# Former Table 6, excluded: where the new IPO323 WT insertions land
S6_FEATURE_ORDER = ["TE", "gene", "intergenic", "H3K4me2", "H3K9me3", "H3K27me3", "accessory", "mean_kimura"]


def s6_features():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "INS", "INS_permtests.tsv"), sep="\t")
    t = t[t.test_type == "feature"].copy()
    t["o"] = t.test.map({k: i for i, k in enumerate(S6_FEATURE_ORDER)})
    t["universe"] = t.universe.map({"genome": "whole genome", "TE": "TE bp only"})
    return t.sort_values(["universe", "o"], ascending=[False, True]).drop(columns=["o", "test_type"])


def s6_chromosomes():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "INS", "INS_chromosomes.tsv"), sep="\t")
    t["chrom"] = t.chrom.str.replace("_RagTag", "", regex=False)
    return t


S6_PERM_COLS = {"universe": "random placement", "test": "test", "observed": "observed",
                "perm_mean": "expected (mean)", "perm_sd": "expected SD", "perm_q025": "expected 2.5 %",
                "perm_q975": "expected 97.5 %", "z": "z", "P": "P", "P_BH": "P (BH)", "alternative": "alternative",
                "n_perm": "permutations", "class": "TE class at the site"}
S6_CHROM_COLS = {"chrom": "chromosome", "accessory": "accessory", "length": "length (bp)", "TE_bp": "TE bp",
                 "observed": "observed", "expected_genome": "expected, whole genome",
                 "genome_q025": "whole genome 2.5 %", "genome_q975": "whole genome 97.5 %",
                 "P_genome": "P whole genome", "P_genome_BH": "P whole genome (BH)",
                 "expected_TE": "expected, TE bp only", "TE_q025": "TE bp 2.5 %", "TE_q975": "TE bp 97.5 %",
                 "P_TE": "P TE bp", "P_TE_BH": "P TE bp (BH)"}
S6_FAM_COLS = {"family": "TE family at the site", "class": "TE class", "insertions": "insertions",
               "TE_bp": "family bp", "share_TE_bp": "share of TE bp", "expected": "expected", "fold": "fold",
               "P_binom": "P binomial", "P_BH": "P (BH)"}
TABLES[6] = {
    "notes": [
        ("Insertions", "Unique new TE insertions of IPO323 WT (T27 populations + single colonies; pbsv / TrEMOLO calls, "
                       "TE_01_SV_TE.py; the same set as Supplementary Table 4), one 1-bp site per insertion on the "
                       "IPO323 WT parent assembly."),
        ("Features", "TE = Earl Grey copies (simple repeats, low complexity, satellites, RNA genes excluded); gene = "
                     "gene bodies of the lifted annotation; intergenic = rest; H3K4me2 / H3K9me3 / H3K27me3 = WT-parent "
                     "MACS2 peaks present in >= 2 of 3 replicates; accessory = chromosomes 14-21."),
        ("Permutations", "regioneR permTest: sites placed uniformly over the whole genome, or over TE bp only (non-TE "
                         "masked); observed = sites overlapping the feature; P from the permutations (alternative "
                         "chosen automatically); BH within each placement x test type. mean_kimura = mean Kimura-2P "
                         "distance of the TE at the site."),
        ("TE at site", "The innermost (shortest) TE copy covering the site gives its class and family."),
        ("Families", "Insertions per TE family at the site vs the family's share of TE bp; two-sided binomial test, "
                     "BH over all families.")],
    "parts": {
        "a": (s6_features, "F_STable6a_features.tsv", "a features", S6_PERM_COLS, 3),
        "b": (copy_from_local("INS/INS_TE_classes.tsv"), "F_STable6b_TE_classes.tsv", "b TE classes", S6_PERM_COLS,
              3),
        "c": (s6_chromosomes, "F_STable6c_chromosomes.tsv", "c chromosomes", S6_CHROM_COLS, 3),
        "d": (copy_from_local("INS/INS_TE_families.tsv"), "F_STable6d_TE_families.tsv", "d TE families",
              S6_FAM_COLS, 4)}}


# Former Table 7, excluded: passenger subgroups in the IPO323 parents
S7_VARS = {"TPM_WT": "TPM WT", "TPM_+dim2": "TPM +dim2", "log2FC_shrunk": "log2FC +dim2 / WT",
           "meth_WT": "5mC WT (%)", "meth_+dim2": "5mC +dim2 (%)", "delta5mC": "delta 5mC (% points)",
           **{f"{m}_{g}": f"{m} {g}" for m in ("H3K4me2", "H3K9me3", "H3K27me3") for g in ("WT", "+dim2")}}
S7_PAIRED = {"TPM": "TPM", "5mC": "5mC", "H3K4me2": "H3K4me2", "H3K9me3": "H3K9me3", "H3K27me3": "H3K27me3"}


def s7_summary():
    s = pd.read_csv(os.path.join(LOCAL_OUT, "RNA", "IPO323_passenger_subgroups_summary.tsv"), sep="\t")
    out = s[["group", "n"]].copy()
    for v, lab in S7_VARS.items():
        out[f"{lab} median"] = s[f"{v}_median"]
        out[f"{lab} IQR"] = [f"{a:.2f} - {b:.2f}" if pd.notna(a) else "" for a, b in zip(s[f"{v}_q25"], s[f"{v}_q75"])]
    for v, lab in S7_PAIRED.items():
        out[f"{lab}: +dim2 - WT (median, paired)"] = s[f"{v}_median_dim2_minus_WT"]
        out[f"{lab}: paired P (BH)"] = s[f"{v}_P_BH_paired_wilcoxon"]
    return out


def s7_tests():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "RNA", "IPO323_passenger_subgroups_tests.tsv"), sep="\t")
    t["variable"] = t.variable.map(lambda x: S7_VARS.get(x, x))
    return t


S7_TEST_COLS = {"group_a": "group a", "group_b": "group b", "variable": "variable", "n_a": "n a", "n_b": "n b",
                "median_a": "median a", "median_b": "median b", "P_MWU": "P Mann-Whitney",
                "P_MWU_BH": "P Mann-Whitney (BH)", "P_stratified": "P stratified by compartment",
                "P_stratified_BH": "P stratified (BH)"}
TABLES[7] = {
    "notes": [
        ("Groups", "Passenger copies (fam_148 / 164 / 1222) of the IPO323 WT parent: not expressed; expressed (>= 1 "
                   "CPM in >= 2 of 3 replicates in WT or +dim2) with a 5mC gain in +dim2 (delta above the "
                   "Gaussian-mixture cut-off, 12.7 % points); expressed without a gain (RNA_03). Reference rows: all "
                   "passengers, pilot (fam_1058), other TEs."),
        ("Variables", "TPM = mean of 3 replicates (RNA_03); log2FC = TElocal DESeq2 +dim2 / WT, ashr-shrunk (RNA_01); "
                      "5mC = mean CpG methylation per copy (pb-CpG-tools); marks = log2 ChIP / input over the copy, "
                      "unique reads, normalised to the genome mean (CHIP_02); copies without mappable signal "
                      "missing."),
        ("a", "Median and interquartile range per group; +dim2 vs WT per copy: median difference and paired Wilcoxon "
              "P, BH over all paired tests of the table."),
        ("b", "Between subgroups, only variables that do not define the groups: expression (TPM, log2FC) is not "
              "tested between not expressed and expressed copies, 5mC +dim2 / delta 5mC not between 5mC gain and no "
              "gain. Two-sided Mann-Whitney and van Elteren stratified by compartment (core / accessory); BH over "
              "all tests of the table."),
        ("c / all copies", "All passenger copies regardless of expression: 5mC gain = delta 5mC (+dim2 - WT) > 10 % "
                           "points (fixed cut-off), no gain otherwise, no 5mC data = copy without CpG calls; counts by "
                           "family and expression. Rows 'passenger (all): 5mC gain / no 5mC gain' in a and the last "
                           "test block in b use the same split (expression is not a defining variable there).")],
    "parts": {
        "a": (s7_summary, "F_STable7a_groups.tsv", "a groups", {}, 2),
        "b": (s7_tests, "F_STable7b_tests.tsv", "b subgroup tests", S7_TEST_COLS, 3),
        "c": (copy_from_local("RNA/IPO323_passenger_5mC_gain_counts.tsv"), "F_STable7c_5mC_gain_counts.tsv",
              "c 5mC gain all copies", {"cut_off_pp": "cut-off (% points)"}, 1)}}


# Former Table 8 (now 9): genes at the new IPO323 WT insertions
def s8_genes():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "GENE", "GENE_insertion_gene_table.tsv"), sep="\t", low_memory=False)
    t["site"] = t.chrom.str.replace("_RagTag", "", regex=False) + ":" + t.pos.astype(str)
    t["product"] = t["product"].replace("---NA---", "")
    cols = ["site", "fam_label", "callers", "found_in", "populations", "pop_freq_pct", "pop_freq_max_pct",
            "single_colonies", "SC_freq_pct", "in_R3_SC2", "in_SC2_assembly", "gene", "product", "strand",
            "compartment", "class", "position", "distance_bp"]
    rna = ["TPM_IPO323_WT_parent", "TPM_IPO323_WT_18C_R3_SC2", "TPM_IPO323_dim2_parent", "TPM_IPO323_dim2_18C_R2_SC1",
           "log2FC_WT_all", "padj_WT", "cpm_expressed_WT", "log2FC_+dim2_all", "padj_+dim2", "in_novel_DUP_DEL_WT"] + \
        [f"chip_delta_{g}_{m}" for g in ("WT", "+dim2") for m in ("H3K4me2", "H3K9me3", "H3K27me3")]
    for c in ["in_R3_SC2", "in_SC2_assembly", "cpm_expressed_WT", "in_novel_DUP_DEL_WT"]:
        if c in t:
            t[c] = t[c].map({True: "yes", False: "no", "True": "yes", "False": "no"})
    t[rna[1:]] = t[rna[1:]].astype(object)
    t.loc[t.in_R3_SC2 != "yes", rna[1:]] = None            # expression / ChIP of the evolved lines only for R3 SC2 insertions
    return t[cols + [c for c in rna if c in t]]


S8_COLS = {"site": "insertion site (chrom:pos)", "fam_label": "inserted TE family", "callers": "callers",
           "found_in": "found in", "populations": "populations", "pop_freq_pct": "population frequency (%)",
           "pop_freq_max_pct": "max population frequency (%)", "single_colonies": "single colonies",
           "SC_freq_pct": "single-colony read frequency (%)", "in_R3_SC2": "in WT R3 SC2 (RNA-seq / ChIP line)",
           "in_SC2_assembly": "insertion in the SC2 assembly", "gene": "gene", "product": "gene description",
           "strand": "strand", "compartment": "compartment", "class": "position class", "position": "position",
           "distance_bp": "distance to the gene (bp)", "TPM_IPO323_WT_parent": "TPM WT parent",
           "TPM_IPO323_WT_18C_R3_SC2": "TPM WT R3 SC2", "TPM_IPO323_dim2_parent": "TPM +dim2 parent",
           "TPM_IPO323_dim2_18C_R2_SC1": "TPM +dim2 R2 SC1", "log2FC_WT_all": "log2FC WT R3 SC2 / WT parent",
           "padj_WT": "P adj WT", "cpm_expressed_WT": "expressed (CPM filter, WT)",
           "log2FC_+dim2_all": "log2FC +dim2 R2 SC1 / +dim2 parent", "padj_+dim2": "P adj +dim2",
           "in_novel_DUP_DEL_WT": "in a novel DUP / DEL of WT R3 SC2",
           **{f"chip_delta_{g}_{m}": f"{m} change {g} (evolved - parent)" for g in ("WT", "+dim2")
              for m in ("H3K4me2", "H3K9me3", "H3K27me3")}}
TABLES[8] = {
    "notes": [
        ("Insertions", "Unique new TE insertions of IPO323 WT (T27 populations + single colonies; pbsv / TrEMOLO, "
                       "TE_01). One row per insertion x gene; insertions "
                       "without a gene in reach are not listed. Coordinates on the IPO323 WT parent assembly."),
        ("Frequency", "% of reads supporting the insertion per sample (pbsv VAF; TrEMOLO frequency for TrEMOLO-only "
                      "calls). Found in: pop = only in T27 populations, SC = only in single colonies, pop + SC = both. "
                      "Single colonies are clonal (expected ~100 %)."),
        ("SC2 assembly", "WT R3 SC2 insertions: >= 300 bp of SC2-only sequence within 100 bp of the call in the WT "
                         "parent -> SC2 assembly alignment (lib_sc2_insertions)."),
        ("Genes", "Genes with the site inside, <= 5 kb upstream or <= 3 kb downstream (strand-aware). Position: up "
                  "<= 1 kb / 1-3 kb / 3-5 kb, 5'UTR, CDS, intron, 3'UTR, down <= 1 kb / 1-3 kb. Class as in Fig 4: "
                  "5' end (up <= 3 kb + 5'UTR), inside (CDS + intron), 3' side (3'UTR + down <= 3 kb), far upstream "
                  "(up 3-5 kb). Description = product of the lifted IPO323 annotation."),
        ("Expression", "TPM = mean of 3 replicates. log2FC = DESeq2 (ashr) evolved vs parent of the same genotype "
                       "(RNA_06); WT R3 SC2 carries the insertion, +dim2 R2 SC1 does not (comparison line). Expressed "
                       "= >= 1 CPM in >= 2 of 3 replicates (genes tested in Fig 4). Evolved-line values only for "
                       "insertions in WT R3 SC2."),
        ("ChIP", "Change in the gene (evolved - parent, genome-normalised z; CHIP_11); genes containing or within 250 bp of an "
                 "insertion have no WT value (CHIP_11 leaves them out: the inserted sequence would be read as signal "
                 "of the gene).")],
    "parts": {
        "a": (s8_genes, "F_STable9_insertion_genes.tsv", "insertion genes", S8_COLS, 3)}}


def snp_genes(genotype):
    scripts = os.path.join(WP2, "FINAL", "local")
    if os.path.isfile(os.path.join(scripts, "GENE_01_matched_effects.py")):
        sys.path.insert(0, scripts)
    else:
        scripts = os.path.join(os.path.dirname(os.path.realpath(__file__)), "..", "local")
        for part in ("PART2", "PART3", "PART4"):
            sys.path.insert(0, os.path.join(scripts, part))
    from GENE_01_matched_effects import POS2CLASS

    snps = pd.read_csv(os.path.join(LOCAL_OUT, "GENE", "GENE_SNPs_per_sample.tsv"),
                       sep="\t", dtype={"chrom": str}, low_memory=False)
    genes = pd.read_csv(os.path.join(LOCAL_OUT, "GENE", "GENE_all_genes.tsv"), sep="\t", low_memory=False)
    keys = ["chrom", "pos", "ref", "alt"]
    wt_sites = set(map(tuple, snps.loc[(snps.genotype == "WT") &
                                       (snps["sample"] == "1_IPO323-WT_18C_R3_SC2"), keys].to_numpy()))
    dim2_sites = set(map(tuple, snps.loc[(snps.genotype == "dim2") &
                                         (snps["sample"] == "2_IPO323_+dim2_18C_R2_SC1"), keys].to_numpy()))
    snps = snps[snps.genotype == genotype].copy()
    if snps.empty:
        raise ValueError(f"No IPO323 {genotype} SNPs in GENE_SNPs_per_sample.tsv")
    if snps.duplicated(keys + ["sample"]).any():
        raise ValueError(f"Duplicate {genotype} SNP/sample calls in GENE_SNPs_per_sample.tsv")
    if not snps["type"].isin(["pop", "SC"]).all():
        raise ValueError(f"Unexpected {genotype} SNP sample type")
    if genes.gene.duplicated().any():
        raise ValueError("Duplicate gene IDs in GENE_all_genes.tsv")

    def label(row):
        return f"pop {row.replicate}" if row.type == "pop" else " ".join(row.sample.split("_")[-2:])

    rows = []
    for key, group in snps.groupby(keys, sort=False, dropna=False):
        for col in ["snp_class", "trinuc", "context3", "in_TE", "genes_within_reach"]:
            if group[col].nunique(dropna=False) != 1:
                raise ValueError(f"Inconsistent {col} for SNP {key}")
        first = group.iloc[0]
        pop = group[group["type"] == "pop"].sort_values("sample")
        sc = group[group["type"] == "SC"].sort_values("sample")

        def names(calls):
            return ", ".join(label(r) for r in calls.itertuples())

        def frequencies(calls):
            return "; ".join(f"{label(r)} {100 * r.AF:.1f}" for r in calls.itertuples() if pd.notna(r.AF))

        site = {"site": f"{key[0].replace('_RagTag', '')}:{key[1]}", "ref": key[2], "alt": key[3],
                "snp_class": first.snp_class, "trinuc": first.trinuc, "context3": first.context3,
                "in_TE": first.in_TE, "found_in": "pop + SC" if len(pop) and len(sc) else
                ("pop" if len(pop) else "SC"), "populations": names(pop), "pop_freq_pct": frequencies(pop),
                "pop_freq_max_pct": 100 * pop.AF.max() if len(pop) else np.nan,
                "single_colonies": names(sc), "SC_freq_pct": frequencies(sc),
                "in_R2_SC1": key in dim2_sites,
                "in_WT_R3_SC2": key in wt_sites}
        context = first.genes_within_reach
        if pd.isna(context) or not context:
            rows.append({**site, "gene": None, "position": None, "class": "intergenic", "distance_bp": None})
        else:
            for entry in context.split("; "):
                gene, position, distance = entry.rsplit(":", 2)
                rows.append({**site, "gene": gene, "position": position, "class": POS2CLASS[position],
                             "distance_bp": int(distance)})

    t = pd.DataFrame(rows)
    if genotype == "dim2":
        carrier = "in_R2_SC1"
        gene_cols = ["gene", "strand", "compartment", "product", "TPM_IPO323_dim2_parent",
                     "expressed_IPO323_dim2_parent", "TPM_IPO323_dim2_18C_R2_SC1",
                     "TPM_IPO323_WT_parent", "TPM_IPO323_WT_18C_R3_SC2",
                     "log2FC_+dim2_all", "padj_+dim2", "cpm_expressed_+dim2", "in_novel_DUP_DEL_+dim2",
                     "log2FC_WT_all", "padj_WT", "in_novel_DUP_DEL_WT"]
        chip_order = ("+dim2", "WT")
        parent_filter, comparison_filter = "expressed_IPO323_dim2_parent", "cpm_expressed_+dim2"
    else:
        carrier = "in_WT_R3_SC2"
        gene_cols = ["gene", "strand", "compartment", "product", "TPM_IPO323_WT_parent",
                     "expressed_IPO323_WT_parent", "TPM_IPO323_WT_18C_R3_SC2",
                     "TPM_IPO323_dim2_parent", "TPM_IPO323_dim2_18C_R2_SC1",
                     "log2FC_WT_all", "padj_WT", "cpm_expressed_WT", "in_novel_DUP_DEL_WT",
                     "log2FC_+dim2_all", "padj_+dim2", "in_novel_DUP_DEL_+dim2"]
        chip_order = ("WT", "+dim2")
        parent_filter, comparison_filter = "expressed_IPO323_WT_parent", "cpm_expressed_WT"
    gene_cols += [f"chip_delta_{g}_{m}" for g in chip_order for m in ("H3K4me2", "H3K9me3", "H3K27me3")]
    t = t.merge(genes[gene_cols], on="gene", how="left", validate="many_to_one", indicator=True)
    if ((t.gene.notna()) & (t["_merge"] != "both")).any():
        raise ValueError("A SNP-associated gene is missing from GENE_all_genes.tsv")
    t = t.drop(columns="_merge")
    t["product"] = t["product"].replace("---NA---", "")
    comparison_cols = gene_cols[6:]
    t.loc[~t[carrier], comparison_cols] = np.nan
    for col in ["in_TE", "in_R2_SC1", "in_WT_R3_SC2", parent_filter,
                comparison_filter, "in_novel_DUP_DEL_+dim2", "in_novel_DUP_DEL_WT"]:
        t[col] = t[col].map({True: "yes", False: "no", "True": "yes", "False": "no"})
    t = t.sort_values([carrier, "site", "ref", "alt", "distance_bp"],
                      ascending=[False, True, True, True, True], na_position="last")
    cols = ["site", "ref", "alt", "snp_class", "trinuc", "context3", "in_TE", "found_in",
            "populations", "pop_freq_pct", "pop_freq_max_pct", "single_colonies", "SC_freq_pct",
            "in_R2_SC1", "in_WT_R3_SC2", "gene", "product", "strand", "compartment",
            "class", "position", "distance_bp"]
    return t[cols + gene_cols[4:]]


def dim2_snp_genes():
    return snp_genes("dim2")


def wt_snp_genes():
    return snp_genes("WT")


DIM2_SNP_COLS = {
    "site": "SNP site (chrom:pos)", "ref": "reference allele", "alt": "alternate allele",
    "snp_class": "SNP class", "trinuc": "trinucleotide", "context3": "3' context", "in_TE": "in a TE",
    "found_in": "found in", "populations": "populations", "pop_freq_pct": "population allele frequency (%)",
    "pop_freq_max_pct": "max population allele frequency (%)", "single_colonies": "single colonies",
    "SC_freq_pct": "single-colony allele frequency (%)", "in_R2_SC1": "in +dim2 R2 SC1 (RNA-seq / ChIP line)",
    "in_WT_R3_SC2": "in WT R3 SC2 (comparison line)", "gene": "gene", "product": "gene description",
    "strand": "strand", "compartment": "compartment", "class": "position class", "position": "position",
    "distance_bp": "distance to the gene (bp)", "TPM_IPO323_dim2_parent": "TPM +dim2 parent",
    "expressed_IPO323_dim2_parent": "expressed (CPM filter, +dim2 parent)",
    "TPM_IPO323_dim2_18C_R2_SC1": "TPM +dim2 R2 SC1", "TPM_IPO323_WT_parent": "TPM WT parent",
    "TPM_IPO323_WT_18C_R3_SC2": "TPM WT R3 SC2", "log2FC_+dim2_all": "log2FC +dim2 R2 SC1 / +dim2 parent",
    "padj_+dim2": "P adj +dim2", "cpm_expressed_+dim2": "expressed (CPM filter, +dim2 comparison)",
    "in_novel_DUP_DEL_+dim2": "in a novel DUP / DEL of +dim2 R2 SC1",
    "log2FC_WT_all": "log2FC WT R3 SC2 / WT parent", "padj_WT": "P adj WT",
    "in_novel_DUP_DEL_WT": "in a novel DUP / DEL of WT R3 SC2",
    **{f"chip_delta_{g}_{m}": f"{m} change {g} (evolved - parent)" for g in ("+dim2", "WT")
       for m in ("H3K4me2", "H3K9me3", "H3K27me3")}}
TABLES["dim2_SNP_genes"] = {
    "notes": [
        ("SNPs", "Unique new IPO323 +dim2 SNPs across available T27 populations and single colonies "
                 "(SNP_01: Mutect2 PASS + read-count criteria); identified by chromosome, position, reference and "
                 "alternate allele. One row per SNP x gene. SNPs without a gene within reach have one intergenic row. "
                 "Coordinates are on the IPO323 WT parent assembly."),
        ("Samples and frequency", "Available SNP calls: populations R1 and R3; single colonies R1 SC3 and R2 SC1. "
                                  "Frequency = alternate-read allele frequency x 100, per called sample. A sample "
                                  "not listed is not a call; it is not necessarily a confirmed absence."),
        ("Genes", "Genes with the site inside, <= 5 kb upstream or <= 3 kb downstream (strand-aware), using "
                  "GENE_01 / GENE_02. Distance is 0 inside. Classes: 5' end = upstream <= 3 kb or 5' UTR; inside = "
                  "CDS or intron; 3' side = 3' UTR or downstream <= 3 kb; far upstream = upstream 3-5 kb."),
        ("Context", "SNP class: ts_CT_GA = C>T/G>A, ts_TC_AG = T>C/A>G, tv = transversion. "
                    "Trinucleotide and 3' context are given for C>T/G>A; in a TE uses filtered Earl Grey annotations."),
        ("Expression", "TPM = mean of 3 replicates. log2FC / P adj = DESeq2 (ashr), evolved vs parent of the same "
                       "genotype (RNA_06). The +dim2 parent CPM filter is >= 1 CPM in >= 2 of 3 parent replicates "
                       "(RNA_03); the +dim2 comparison filter uses the same threshold in either parent or evolved "
                       "replicates (RNA_06). +dim2 parent TPM and filter are shown for all nearby genes; evolved-line comparisons and WT values "
                       "are shown only for SNPs called in +dim2 R2 SC1. WT R3 SC2 is the comparison line; its "
                       "SNP-call status is shown separately. Blank values are unavailable or not applicable."),
        ("ChIP and SV", "ChIP change = evolved - parent in genome-normalised z (CHIP_11). The novel DUP / DEL "
                        "columns flag gene overlap with a novel duplication or deletion in the respective RNA line. "
                        "ChIP values may be missing where CHIP_11 excludes a gene near an insertion.")],
    "parts": {"a": (dim2_snp_genes, "F_STable8_SNP_genes.tsv", "SNP genes", DIM2_SNP_COLS, 3)}}

WT_SNP_COLS = {**DIM2_SNP_COLS,
               "in_WT_R3_SC2": "in WT R3 SC2 (RNA-seq / ChIP line)",
               "in_R2_SC1": "in +dim2 R2 SC1 (comparison line)",
               "expressed_IPO323_WT_parent": "expressed (CPM filter, WT parent)",
               "cpm_expressed_WT": "expressed (CPM filter, WT comparison)"}
TABLES["WT_SNP_genes"] = {
    "notes": [
        ("SNPs", "Unique new IPO323 WT SNPs across available T27 populations and single colonies "
                 "(SNP_01: Mutect2 PASS + read-count criteria); identified by chromosome, position, reference and "
                 "alternate allele. One row per SNP x gene. SNPs without a gene within reach have one intergenic row. "
                 "Coordinates are on the IPO323 WT parent assembly."),
        ("Samples and frequency", "Available SNP calls: populations R1, R2 and R3; single colonies R1 SC4, "
                                  "R2 SC1 and R3 SC2. Frequency = alternate-read allele frequency x 100, per called "
                                  "sample. A sample not listed is not a call; it is not necessarily a confirmed absence."),
        *TABLES["dim2_SNP_genes"]["notes"][2:4],
        ("Expression", "TPM = mean of 3 replicates. log2FC / P adj = DESeq2 (ashr), evolved vs parent of the same "
                       "genotype (RNA_06). The WT parent CPM filter is >= 1 CPM in >= 2 of 3 parent replicates "
                       "(RNA_03); the WT comparison filter uses the same threshold in either parent or evolved "
                       "replicates (RNA_06). WT parent TPM and filter are shown for all nearby genes; evolved-line "
                       "comparisons and +dim2 values are shown only for SNPs called in WT R3 SC2. +dim2 R2 SC1 is "
                       "the comparison line; its SNP-call status is shown separately. Blank values are unavailable "
                       "or not applicable."),
        TABLES["dim2_SNP_genes"]["notes"][5]],
    "parts": {"a": (wt_snp_genes, "F_STable7_SNP_genes.tsv", "SNP genes", WT_SNP_COLS, 3)}}


# Former Table 9 (now 10): known TF motifs in the new LINE insertions
def s9_motifs():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "MOTIF", "MOTIF02_final_table.tsv"), sep="\t")
    for c in ("enriched_new", "enriched_old_nogain"):
        t[c] = t[c].map({True: "yes", False: "no"})
    return t


def _s9_cols():
    tests = {"new_vs_otherTEs": "new insertions vs matched other TEs", "new_vs_genome": "new insertions vs genome",
             "old_nogain_vs_otherTEs": "expressed passengers (no 5mC gain) vs matched other TEs",
             "old_nogain_vs_genome": "expressed passengers (no 5mC gain) vs genome"}
    r = {"motif_id": "JASPAR ID", "TF": "TF", "TF_class": "TF class", "TF_family": "TF family",
         "consensus": "motif consensus", "n_tests": "tests with q < 0.05",
         "enriched_new": "enriched in the new insertions (both tests)",
         "enriched_old_nogain": "enriched in the expressed passengers (both tests)",
         "n_new_groups": "new-insertion consensus groups", "n_new_groups_with_site": "groups with a site",
         "n_new_groups_with_site_first100bp": "groups with a site in the first 100 bp"}
    for k, lab in tests.items():
        r.update({f"q_{k}": f"q, {lab}", f"enrichment_{k}": f"enrichment, {lab}",
                  f"pct_primary_{k}": f"% sequences with a site, {lab.split(' vs ')[0]} ({k})",
                  f"pct_control_{k}": f"% sequences with a site, control ({k})"})
    return r


S9_NOTES = [
    ("Sequences", "new = every unique new TE insertion of IPO323 WT except fam_1058 (one sequence per insertion, "
                  "LINE_00); expressed passengers = old passenger copies expressed without a 5mC gain (WT parent); "
                  "controls = the matched other-TE copies (PART3) and random windows of the WT parent genome (5 x, "
                  "same lengths). Near-identical sequences (>= 99 % identity over >= 90 %) collapsed to one."),
    ("Enrichment", "SEA (MEME suite) with JASPAR 2024 CORE fungi non-redundant; Fisher exact test on sequences with "
                   ">= 1 site; q < 0.05. SEA tests whole sequences, not positions within them."),
    ("Consensus sites", "FIMO (p < 1e-4, 1st-order Markov background of the WT parent) on the consensus of the main "
                        "new-insertion group (most insertions); region 5' end = site in the first 100 bp. P vs "
                        "shuffled = sites on the consensus vs 1,000 dinucleotide shuffles (whole consensus and first "
                        "100 bp), BH per group (MOTIF_01).")]


def s10_snps():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "GENE", "GENE_SNPs_per_sample.tsv"), sep="\t", low_memory=False)
    t["gene_product"] = t["gene_product"].replace("---NA---", "")
    t["in_TE"] = t.in_TE.map({True: "yes", False: "no", "True": "yes", "False": "no"})
    cols = ["sample", "genotype", "type", "replicate", "chrom", "pos", "ref", "alt", "AF", "alt_reads", "depth",
            "sharing", "replicates", "n_samples", "snp_class", "trinuc", "context3", "in_TE", "gene_class", "gene",
            "gene_product", "gene_distance_bp", "genes_within_reach"]
    return t[[c for c in cols if c in t]]


S10_COLS = {"AF": "allele frequency", "alt_reads": "alt reads", "depth": "depth", "sharing": "shared / private",
            "replicates": "replicates carrying it", "n_samples": "samples carrying it", "snp_class": "SNP class",
            "trinuc": "trinucleotide", "context3": "3' context", "in_TE": "in a TE",
            "gene_class": "position class", "gene": "closest gene (highest-priority class)",
            "gene_product": "gene description", "gene_distance_bp": "distance to the gene (bp)",
            "genes_within_reach": "all genes within reach (gene:position:distance)"}


def s11_tes():
    t = pd.read_csv(os.path.join(LOCAL_OUT, "GENE", "GENE_TE_calls_per_sample.tsv"), sep="\t", low_memory=False)
    t["gene_product"] = t["gene_product"].replace("---NA---", "")
    cols = ["sample", "genotype", "sample_type", "replicate", "chrom", "pos", "fam_label", "caller", "svid",
            "freq_pct", "reads", "cluster", "recurrent_site", "gene_class", "gene", "gene_product", "gene_distance_bp",
            "genes_within_reach"]
    return t[[c for c in cols if c in t]]


S11_COLS = {"fam_label": "TE family", "caller": "caller", "svid": "call id", "freq_pct": "read frequency (%)",
            "reads": "supporting reads", "cluster": "insertion id (Supp Table 8)", "recurrent_site": "recurrent site",
            **{k: v for k, v in S10_COLS.items() if k.startswith("gene")}}
GENE_CONTEXT_NOTE = ("Genes", "Gene context as Supplementary Table 8: every gene with the site inside, <= 5 kb upstream or "
                              "<= 3 kb downstream (strand-aware); position class = the highest-priority class (inside > "
                              "5' end > 3' side > far upstream), intergenic if none. Coordinates on the IPO323 WT parent.")
TABLES[9] = {"notes": S9_NOTES,
             "parts": {"a": (s9_motifs, "F_STable10_motifs.tsv", "motifs", _s9_cols(), 4)}}
TABLES[10] = {"notes": [("SNPs", "Every new SNP x sample of IPO323 (PART1 SNP_01: Mutect2 PASS + read-count criteria; "
                                 "both genotypes, T27 populations and single colonies). Shared SNPs appear in every "
                                 "sample that carries them."), GENE_CONTEXT_NOTE],
              "parts": {"a": (s10_snps, "F_STable10_SNPs.tsv", "SNPs", S10_COLS, 3)}}
TABLES[11] = {"notes": [("TE insertions", "Every new TE insertion call x sample of IPO323 WT (TE_01: pbsv / TrEMOLO, "
                                          "T27 populations and single colonies; the IPO323 +dim2 lines have no TE call). "
                                          "Read frequency = pbsv VAF, TrEMOLO frequency for TrEMOLO-only calls."),
                        GENE_CONTEXT_NOTE],
              "parts": {"a": (s11_tes, "F_STable11_TE_insertions.tsv", "TE insertions", S11_COLS, 2)}}

# Only these definitions are part of the final table set; the original script is in the backup.
TABLES = {4: TABLES[4], 5: TABLES[3], 6: TABLES[5], 7: TABLES["WT_SNP_genes"],
          8: TABLES["dim2_SNP_genes"], 9: TABLES[8], 10: TABLES[9]}


def build_table(n):
    spec = TABLES[n]
    name = f"F_STable{n}"
    src_dir = os.path.join(FIGDIR, "source_data_renumbered", name)
    os.makedirs(src_dir, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    tabs = {}
    for p, (builder, fsrc, _, ren, _) in spec["parts"].items():
        path = os.path.join(src_dir, fsrc)
        if os.path.isdir(LOCAL_OUT):
            builder().to_csv(path, sep="\t", index=False, float_format="%.6g")
        tabs[p] = pd.read_csv(path, sep="\t").rename(columns=ren)
    xlsx = os.path.join(OUT, f"{name}.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        from openpyxl.styles import Font
        pd.DataFrame(spec["notes"], columns=["part", "note"]).to_excel(xw, sheet_name="notes", index=False)
        for p, (_, _, sheet, _, dec) in spec["parts"].items():
            t = tabs[p].copy()
            if "strain" in t.columns:                                   # display names (IR01_26b, IR01_48b)
                t["strain"] = t.strain.map(lambda x: STRAIN_LABELS.get(x, x))
            pc = [c for c in t.columns                                  # keep P values in full precision
                  if "P" in c.split() or "padj" in c.lower() or c.lower().split()[0] in ("p", "q")]
            num = t.select_dtypes("number").columns.difference(pc)
            t[num] = t[num].round(dec)
            if FILL_EMPTY is not None:          # Nature Comms: every cell of a table carries an entry
                t = t.fillna(FILL_EMPTY).replace(r"^\s*$", FILL_EMPTY, regex=True)
            t.to_excel(xw, sheet_name=sheet, index=False, startrow=1)
            # Add title row if present in spec
            if "title" in spec:
                ws = xw.sheets[sheet]
                ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(t.columns))
                ws.cell(1, 1, spec["title"]).font = Font(bold=True)
    print(f"Source data -> {src_dir}\nWrote {xlsx}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", choices=[str(k) for k in TABLES],
                    help="build only the selected final table")
    a = ap.parse_args()
    keys = {str(k): k for k in TABLES}
    for n in ([keys[a.table]] if a.table else TABLES):
        build_table(n)


if __name__ == "__main__":
    main()
