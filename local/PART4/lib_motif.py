"""Shared paths and helpers of the PART4 motif scripts (MOTIF_01_consensus_scan.py, MOTIF_02_sea.py).

Tools    MEME suite (fimo, sea, fasta-shuffle-letters, fasta-get-markov) and BLAST+ (blastn), resolved once inside the
         conda env of MOTIF_CONDA_RUN (default: conda run -n macs3) and then called directly.
Motifs   JASPAR 2024 CORE fungi non-redundant (MEME format); TF class / family per motif from the JASPAR REST API,
         cached in local/out/MOTIF/JASPAR2024_fungi_classes.tsv (fetched once if the cache is missing).
"""
import io
import json
import os
import subprocess
import time
import urllib.request
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_stats import bh  # noqa: E402,F401  (one BH for every script)

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
OUT = os.path.join(LOCAL_OUT, "MOTIF")
CONDA_RUN = os.environ.get("MOTIF_CONDA_RUN", "conda run -n macs3").split()
JASPAR = f"{WP2}/data/01_annotations/motifs/JASPAR2024_CORE_fungi_non-redundant_pfms_meme.txt"
JASPAR_CLASSES = os.environ.get("JASPAR_CLASSES", os.path.join(OUT, "JASPAR2024_fungi_classes.tsv"))
JASPAR_HOSTS = ["https://jaspar.elixir.no", "https://jaspar.genereg.net"]
PARENT_FA = f"{WP2}/data/00_genomes/post_evol_assemblies/ragtag/IPO323_WT_parent.clean.fasta"
GROUP_FA = os.path.join(LOCAL_OUT, "LINEs", "05.LINEs.1_group_consensus.fa")       # PART2 LINE_01 section 4
FIMO_P = 1e-4
SEED = 1
_TOOLS = {}


def tool(name):
    """absolute path of a tool in the conda env (one `conda run` per tool, not per call)"""
    if name not in _TOOLS:
        r = subprocess.run(CONDA_RUN + ["which", name], capture_output=True, text=True)
        p = r.stdout.strip().split("\n")[-1] if r.returncode == 0 else ""
        _TOOLS[name] = p or name
    return _TOOLS[name]


def sh(cmd):
    r = subprocess.run([tool(cmd[0])] + cmd[1:], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{' '.join(cmd)}\n{r.stderr[-2000:]}")
    return r.stdout


def read_fasta(path, keep=None):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf).upper()
    return seqs


def write_fasta(path, recs):
    with open(path, "w") as f:
        for n, s in recs:
            f.write(f">{n}\n{s}\n")


def consensuses():
    """group -> (family, sequence) from the LINE_01 consensus FASTA (headers G<n>_consensus|fam_x|...)"""
    return {k.split("|")[0].replace("_consensus", ""): (k.split("|")[1], s) for k, s in read_fasta(GROUP_FA).items()}


def markov_background(tmp):
    """1st-order Markov background of the WT parent genome (FIMO --bfile)"""
    f = os.path.join(tmp, "bg.txt")
    with open(f, "w") as h:
        h.write(sh(["fasta-get-markov", "-m", "1", PARENT_FA]))
    return f


def fimo(fasta, bfile):
    """every FIMO hit (p < FIMO_P) of the JASPAR motifs in `fasta`"""
    txt = sh(["fimo", "--text", "--thresh", str(FIMO_P), "--bfile", bfile, JASPAR, fasta])
    d = pd.read_csv(io.StringIO(txt), sep="\t")
    d.columns = [c.lstrip("#").strip() for c in d.columns]
    return d.rename(columns={"pattern name": "motif_id", "sequence name": "sequence_name", "p-value": "p_value",
                             "q-value": "q_value", "matched sequence": "matched_sequence"})


def best_group(seqs, tmp):
    """seqs: dict id -> sequence; best consensus group per id = highest total blastn bitscore (e <= 1e-10)"""
    q = os.path.join(tmp, "bg_query.fa")
    write_fasta(q, seqs.items())
    txt = sh(["blastn", "-task", "blastn", "-query", q, "-subject", GROUP_FA, "-evalue", "1e-10", "-dust", "no",
              "-outfmt", "6 qseqid sseqid bitscore"])
    if not txt.strip():
        return pd.Series(dtype=object)
    B = pd.read_csv(io.StringIO(txt), sep="\t", header=None, names=["id", "group", "bits"], dtype={"id": str})
    B["group"] = B.group.str.split("|").str[0].str.replace("_consensus", "", regex=False)
    return B.groupby(["id", "group"]).bits.sum().reset_index().sort_values("bits", ascending=False) \
        .drop_duplicates("id").set_index("id").group


def motifs():
    """JASPAR motif table: motif_id, name, class, family (class / family from the cache, fetched if missing)"""
    ids = []
    for line in open(JASPAR):
        if line.startswith("MOTIF"):
            f = line.split()
            ids.append((f[1], f[2] if len(f) > 2 else f[1]))
    if not os.path.exists(JASPAR_CLASSES):
        if "JASPAR_CLASSES" in os.environ:
            raise FileNotFoundError(f"Missing JASPAR class cache: {JASPAR_CLASSES}")
        _fetch_classes(ids)
    c = pd.read_csv(JASPAR_CLASSES, sep="\t")
    M = pd.DataFrame(ids, columns=["motif_id", "name"]).merge(c[["motif_id", "class", "family"]], on="motif_id",
                                                               how="left")
    M["class"] = M["class"].fillna("unclassified")
    return M


def _fetch_classes(ids):
    def get(url):
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.loads(r.read().decode())

    def flat(v):
        return "; ".join(map(str, v)) if isinstance(v, list) else v

    host = next((h for h in JASPAR_HOSTS if _try(lambda: get(f"{h}/api/v1/matrix/{ids[0][0]}/?format=json"))), None)
    if host is None:
        raise SystemExit(f"JASPAR API not reachable; save motif_id / class / family as {JASPAR_CLASSES} by hand")
    rows = []
    for mid, nm in ids:
        e = _try(lambda: get(f"{host}/api/v1/matrix/{mid}/?format=json")) or {}
        rows.append(dict(motif_id=mid, name=e.get("name") or nm, **{"class": flat(e.get("class")) or "unclassified"},
                         family=flat(e.get("family"))))
        time.sleep(0.05)
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(JASPAR_CLASSES, sep="\t", index=False)
    print(f"JASPAR classes -> {JASPAR_CLASSES}")


def _try(f):
    try:
        return f()
    except Exception:
        return None
