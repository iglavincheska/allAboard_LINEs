#!/usr/bin/env python3
"""
LINE_00_insertion_fasta.py
------------------------
Sequences of all novel TE insertions (INS/DUP) of IPO323 WT, population + single colonies from
the unique-insertion table 05.T27_TE_calls_IPO323_WT.tsv, generated from TE_01_SV_TE.py.

Where each sequence comes from
  pbsv calls (caller "pbsv", "pbsv only", "pbsv + TrEMOLO"):
      INS -> ALT allele of the call in <SV_DIR>/<sample>.pbsv.vcf (matched on the VCF ID = svid), accepted only if the
             record lies on the call's chromosome within VCF_TOL bp of its position. Joint-only calls carry the ID
             of the joint pbsv call, which can be the ID of a DIFFERENT record in the per-sample VCF (IDs are
             numbered per file): if the per-sample record is not at the call's position, the ALT is taken from the
             joint VCF (JOINT_VCF, same ID and position check; src=pbsv_joint_ALT)
      DUP -> symbolic <DUP>: reference segment POS..END cut from REF_FASTA (the parent assembly)
  TrEMOLO-only calls, and pbsv calls without a usable ALT:
      TrEMOLO ET_FIND_FA (<TREMOLO_DIR>/<sample>.ccs.merged/OUTSIDER/ET_FIND_FA/TE_REPORT_FOUND_*.fasta),
      matched on the SV id in the header, else same chromosome and start within TREMOLO_TOL bp (nearest);
      all family files are searched (the TrEMOLO family can differ from the pbsv family).

Outputs (OUT_DIR)
  LINE00_IPO323_WT_TE_calls.fa              every call that got a sequence
  LINE00_IPO323_WT_TE_unique.fa             one sequence per unique insertion (cluster); representative =
                                        pbsv ALT > TrEMOLO > reference DUP segment, population before SC,
                                        then longest
  LINE00_IPO323_WT_TE_unique_<family>.fa    the unique file split by family (cluster family, as in the pie)
  LINE00_IPO323_WT_TE_extraction.tsv        per call: source of the sequence, length, or why none was found
  Header: >cluster<N>|<family>|<sample>|<chrom>:<pos>|<svid>|<caller>|src=<pbsv_ALT|ref_DUP|TrEMOLO>|len=<bp>
"""

import glob
import gzip
import os
import re

import pandas as pd

LINE = "IPO323_WT"
WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
TABLE_DIR = os.path.join(LOCAL_OUT, "TE")
CALLS_TABLE = os.path.join(TABLE_DIR, "05.T27_TE_calls_IPO323_WT.tsv")
SV_DIR = f"{WP2}/data/09_PacBio/FINAL/SVs/per_sample"
REF_FASTA = f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_parent.clean.fasta"
TREMOLO_DIR = os.environ.get("TREMOLO_DIR", "/Users/iglavinchesk/packages/TrEMOLO/results")
ET_PATTERN = os.path.join(TREMOLO_DIR, "{sample}.ccs.merged", "OUTSIDER", "ET_FIND_FA")
OUT_DIR = os.path.join(LOCAL_OUT, "LINEs", "fasta")
TREMOLO_TOL = 20        # bp, position fallback for TrEMOLO sequences
VCF_TOL = 10            # bp, a VCF record (per-sample or joint) is used only if it lies this close to the call
JOINT_VCF = f"{WP2}/data/09_PacBio/FINAL/SVs/IPO323.joint.pbsv.vcf.gz"   # joint pbsv call of the IPO323 samples
MAX_DUP_LEN = 50000     # DUPs longer than this are not cut from the reference (flagged instead)


# ---------------------------------------------------------------------------
def read_fasta(path, upper=True):
    recs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:], []
            else:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return [(h, s.upper() if upper else s) for h, s in recs]


def chrom_key(name):
    m = re.search(r"(chr_?\d+|\d+_RagTag|mt)", name, re.I)
    if not m:
        return name
    k = m.group(1).lower()
    return "chr_" + re.sub(r"\D", "", k) if re.search(r"\d", k) else k


def vcf_records(path, ids):
    """svid -> (chrom, pos, alt, end) for the requested IDs."""
    out = {}
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if f[2] in ids:
                m = re.search(r"(?:^|;)END=(\d+)", f[7])
                out[f[2]] = (f[0], int(f[1]), f[4], int(m.group(1)) if m else None)
    return out


def tremolo_index(sample):
    """list of dicts (chrom, start, sv_id, family, seq) from ET_FIND_FA of one sample."""
    et_dir = ET_PATTERN.format(sample=sample)
    out = []
    for fa in sorted(glob.glob(os.path.join(et_dir, "TE_REPORT_FOUND_*.fasta"))):
        fam = re.sub(r"^TE_REPORT_FOUND_", "", os.path.splitext(os.path.basename(fa))[0])
        for hdr, seq in read_fasta(fa):
            p = hdr.split(":")      # chrom:<INS>:start:end:SV_ID:RS:...
            try:
                out.append({"chrom": p[0], "start": int(p[2]), "sv_id": p[4], "family": fam, "seq": seq,
                            "orig": hdr})
            except (IndexError, ValueError):
                continue
    return out, os.path.isdir(et_dir)


def tremolo_match(entries, svid, chrom, pos):
    hit = [e for e in entries if svid and e["sv_id"] == svid]
    if hit:
        return hit[0], "svid"
    near = [e for e in entries if chrom_key(e["chrom"]) == chrom_key(chrom) and abs(e["start"] - pos) <= TREMOLO_TOL]
    if near:
        return min(near, key=lambda e: abs(e["start"] - pos)), "position"
    return None, ""


def write_fasta(path, recs):
    with open(path, "w") as fh:
        for h, s in recs:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


# ---------------------------------------------------------------------------
os.makedirs(OUT_DIR, exist_ok=True)
calls = pd.read_csv(CALLS_TABLE, sep="\t", dtype={"chrom": str, "svid": str})
calls["svid"] = calls["svid"].fillna("")
print(f"{len(calls)} calls, {calls.cluster.nunique()} unique insertions, {calls['sample'].nunique()} samples")

ref = {chrom_key(h.split()[0]): s for h, s in read_fasta(REF_FASTA)} if os.path.exists(REF_FASTA) else {}
if not ref:
    print(f"  WARNING: {REF_FASTA} not found — DUP sequences cannot be cut from the reference")

def at_call(v, chrom, pos):
    """VCF record v = (chrom, pos, alt, end) on the call's chromosome within VCF_TOL bp of its position."""
    return v is not None and chrom_key(v[0]) == chrom_key(chrom) and abs(v[1] - int(pos)) <= VCF_TOL


jrec = vcf_records(JOINT_VCF, set(calls.svid)) if os.path.exists(JOINT_VCF) else {}
if not jrec:
    print(f"  WARNING: {JOINT_VCF} not found / no IDs matched — joint-only calls fall back to TrEMOLO")

rows, seqs = [], []
for smp, d in calls.groupby("sample"):
    vcf = os.path.join(SV_DIR, f"{smp}.pbsv.vcf.gz")
    vrec = vcf_records(vcf, set(d.svid)) if os.path.exists(vcf) else {}
    if not os.path.exists(vcf):
        print(f"  WARNING {smp}: no VCF {vcf}")
    tre, has_et = tremolo_index(smp)
    if not has_et:
        print(f"  WARNING {smp}: no ET_FIND_FA ({ET_PATTERN.format(sample=smp)})")
    for i, r in d.iterrows():
        seq, src, note = None, "", ""
        if r.caller.startswith("pbsv"):
            v, src_v = vrec.get(r.svid), "pbsv_ALT"
            if not at_call(v, r.chrom, r.pos):
                note = "svid not in VCF" if v is None else f"per-sample {r.svid} is at {v[0]}:{v[1]}, not at the call"
                v, src_v = jrec.get(r.svid), "pbsv_joint_ALT"
                if at_call(v, r.chrom, r.pos):
                    note += "; joint VCF record used"
                else:
                    v = None
                    note += "; not in the joint VCF at the call's position"
            if v is None:
                pass
            elif re.fullmatch(r"[ACGTNacgtn]+", v[2]) and len(v[2]) > 1:
                seq, src = v[2].upper()[1:], src_v     # drop the VCF anchor base
            elif v[2] == "<DUP>" and v[3]:
                c = ref.get(chrom_key(v[0]))
                if c is None:
                    note = "DUP chromosome not in REF_FASTA"
                elif v[3] - v[1] > MAX_DUP_LEN:
                    note = f"DUP longer than {MAX_DUP_LEN} bp"
                else:
                    seq, src = c[v[1]:v[3]], "ref_DUP"       # bases POS+1..END (1-based)
            else:
                note = f"ALT {v[2][:10]} has no sequence"
        if seq is None:
            e, how = tremolo_match(tre, r.svid, r.chrom, int(r.pos))
            if e is not None:
                seq, src = e["seq"], f"TrEMOLO ({how})"
                note = (note + "; " if note else "") + f"TrEMOLO family {e['family']}"
            elif not note:
                note = "not found in ET_FIND_FA"
        rows.append({**r.to_dict(), "seq_source": src, "seq_len": len(seq) if seq else 0,
                     "status": "OK" if seq else "NOT_FOUND", "note": note})
        seqs.append(seq or "")      # same position as its row in `rows` (calls are visited per sample, so the
                                    # calls-table index must NOT be used to look sequences up later)

ext = pd.DataFrame(rows)
ext.to_csv(os.path.join(OUT_DIR, f"LINE00_{LINE}_TE_extraction.tsv"), sep="\t", index=False)


def header(r):
    fam = re.sub(r"[^\w().-]+", "_", str(r.cluster_family))
    return (f"cluster{r.cluster}|{fam}|{r['sample']}|{r.chrom}:{int(r.pos)}|{r.svid}|"
            f"{r.caller.replace(' ', '')}|src={r.seq_source.split(' ')[0]}|len={r.seq_len}")


ext["seq"] = seqs
ok = ext[ext.status == "OK"].copy()
bad = ok[ok.seq.str.len() != ok.seq_len]
if len(bad):
    raise SystemExit(f"internal error: {len(bad)} sequences do not match their recorded length")
write_fasta(os.path.join(OUT_DIR, f"LINE00_{LINE}_TE_calls.fa"), [(header(r), r.seq) for _, r in ok.iterrows()])

# representative per unique insertion: pbsv ALT > TrEMOLO > reference DUP segment, population > SC, then longest
ok["rank_src"] = ok.seq_source.str.split(" ").str[0].map({"pbsv_ALT": 0, "pbsv_joint_ALT": 0, "TrEMOLO": 1,
                                                          "ref_DUP": 2})
ok["rank_type"] = (ok.sample_type != "pop").astype(int)
rep = ok.sort_values(["cluster", "rank_src", "rank_type", "seq_len"], ascending=[True, True, True, False]) \
        .drop_duplicates("cluster")
write_fasta(os.path.join(OUT_DIR, f"LINE00_{LINE}_TE_unique.fa"), [(header(r), r.seq) for _, r in rep.iterrows()])
for fam, g in rep.groupby("cluster_family"):
    fname = re.sub(r"[^\w.-]+", "_", str(fam)).strip("_")
    write_fasta(os.path.join(OUT_DIR, f"LINE00_{LINE}_TE_unique_{fname}.fa"), [(header(r), r.seq) for _, r in g.iterrows()])

n_cl = calls.cluster.nunique()
print(f"\ncalls with sequence: {len(ok)}/{len(ext)}  "
      f"({ok.seq_source.str.split(' ').str[0].value_counts().to_dict()})")
print(f"unique insertions with sequence: {len(rep)}/{n_cl}")
if (ext.status != "OK").any():
    print("calls without sequence, by reason:\n", ext[ext.status != "OK"].note.value_counts().to_string())
print(f"Wrote FASTA + LINE00_{LINE}_TE_extraction.tsv to {OUT_DIR}")