#!/usr/bin/env python3
"""
Derive the two MFS1 BLAST tables that Fig 5 e/f read.

Both are BLASTs of the same isolate amplicons against two subjects:

  amplicons_vs_mfs1ref.tsv            amplicons vs the MFS1 reference
                                      (MFS1_IPO323, 4345 bp), with the aligned
                                      sequences, used to place each insert on
                                      the promoter map
  mfs1_w2020_vs_ZymTri_2023.full.tsv  the same amplicons vs the curated TE
                                      library, used to attribute each insert
                                      to a TE family

Both are headerless outfmt 6.  The field lists are fixed by what Fig5.py and
plot_blast_attribution.py expect and must not be reordered.

The BLAST parameters are NOT recoverable from an existing result table, so
they are flags here, with --compare to check a run against a frozen copy:

    python3 MFS1_01_amplicon_blast.py \\
        --amplicons amplicons.fa --mfs1-ref mfs1_atg_plus2000.fasta \\
        --te-library ZymTri_2023.manCurTE.v1_0.fa --out out/MFS1

    python3 MFS1_01_amplicon_blast.py ... \\
        --compare /path/to/figures/source_data/Fig5
"""
import argparse
import glob as globmod
import os
import shutil
import subprocess
import sys
import tempfile

STD = ("qseqid sseqid pident length mismatch gapopen qstart qend "
       "sstart send evalue bitscore qlen slen")
# the two tables were produced by separate BLAST runs with different
# stringency, so each carries its own e-value
TARGETS = {
    "amplicons_vs_mfs1ref.tsv": (STD + " qseq sseq", "mfs1_ref", "evalue_mfs1"),
    "mfs1_w2020_vs_ZymTri_2023.full.tsv": (STD, "te_library", "evalue_te"),
}


def collect_amplicons(paths, pattern, dest, id_from="header",
                      id_map=None, revcomp=False):
    """Concatenate the per-isolate consensus fastas into one query file.

    The amplicons live one fasta per isolate, and BLAST takes a single query,
    so they are joined here.  The record's own header is kept as qseqid by
    default, because that is what the frozen tables carry: the file
    20-BLG17.fasta holds BG17_2022-02-06_IIB, and 20-LM2.fasta holds LM2, so
    the file name is not the isolate id.  --id-from stem overrides that.
    """
    files = []
    for p in paths:
        p = os.path.expanduser(p)
        if os.path.isdir(p):
            files += sorted(globmod.glob(os.path.join(p, pattern)))
        else:
            files.append(p)
    if not files:
        sys.exit(f"no amplicon fasta found (pattern {pattern!r})")

    n_rec, renamed, seen = 0, 0, {}
    with open(dest, "w") as out:
        for f in files:
            stem = os.path.splitext(os.path.basename(f))[0]
            recs = []
            for line in open(f, encoding="utf-8", errors="replace"):
                line = line.rstrip("\n")
                if line.startswith(">"):
                    recs.append([line[1:].strip(), []])
                elif line.strip() and recs:
                    recs[-1][1].append(line.strip())
            if not recs:
                print(f"  warning: no record in {f}")
                continue
            for hdr, seq in recs:
                own = hdr.split()[0] if hdr.split() else stem
                if id_map is not None and len(recs) == 1:
                    if stem not in id_map:
                        print(f"  warning: {stem} not in the id map, skipped")
                        continue
                    name = id_map[stem]
                elif id_from == "stem" and len(recs) == 1:
                    name = stem
                    if own != stem:
                        renamed += 1
                else:
                    name = own
                if name in seen:
                    print(f"  warning: duplicate id {name!r} in "
                          f"{os.path.basename(f)} and {seen[name]}")
                seen[name] = os.path.basename(f)
                body = "".join(seq)
                if revcomp:
                    body = body.upper()[::-1].translate(
                        str.maketrans("ACGTRYKMBVDHN", "TGCAYRMKVBHDN"))
                out.write(f">{name}\n{body}\n")
                n_rec += 1
    print(f"amplicons: {n_rec} record(s) from {len(files)} file(s), "
          f"ids from the {'map' if id_map is not None else id_from}"
          + (f"; {renamed} renamed" if renamed else ""))
    return n_rec


def load_id_map(path):
    """consensus file stem -> isolate id, two columns, tab separated.

    Which isolate a consensus file belongs to is metadata, not something to
    infer: the frozen tables use the file stem for some isolates (21-GG1.fasta
    -> 21-GG1, whose header reads GG1) and the internal header for others
    (20-LM2.fasta -> LM2).  No rule reproduces both, so the mapping is an
    input.  Lines starting with # are ignored.
    """
    m = {}
    for line in open(os.path.expanduser(path), encoding="utf-8",
                     errors="replace"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0] and f[1]:
            m[f[0]] = f[1]
    if not m:
        sys.exit(f"no stem/id pairs read from {path}")
    return m


def write_id_map(paths, pattern, frozen, dest):
    """Draft the sample sheet by matching the consensus files to a frozen
    table's query ids, so the mapping is recorded once and then stands on its
    own.  Every unmatched file is written with an empty id for you to fill in,
    because a guess here silently mislabels an isolate."""
    ids = set()
    with open(frozen, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip():
                ids.add(line.split("\t")[0])
    files = []
    for p in paths:
        p = os.path.expanduser(p)
        files += (sorted(globmod.glob(os.path.join(p, pattern)))
                  if os.path.isdir(p) else [p])
    rows, unresolved = [], 0
    for f in files:
        stem = os.path.splitext(os.path.basename(f))[0]
        hdr = ""
        for line in open(f, encoding="utf-8", errors="replace"):
            if line.startswith(">"):
                hdr = line[1:].split()[0] if line[1:].split() else ""
                break
        hit = ""
        for cand in (stem, hdr):
            if cand and cand in ids:
                hit = cand
                break
        if not hit:                       # a frozen id ending in the header
            near = [i for i in ids if hdr and i.endswith(hdr)]
            hit = near[0] if len(near) == 1 else ""
        if not hit:
            unresolved += 1
        rows.append((stem, hit, hdr))
    with open(dest, "w") as out:
        out.write("# consensus file stem -> isolate id (qseqid)\n")
        out.write("# drafted against %s; blank ids need filling in\n"
                  % os.path.basename(frozen))
        for stem, hit, hdr in rows:
            out.write(f"{stem}\t{hit}\t# header: {hdr}\n")
    print(f"wrote {dest}: {len(rows)} file(s), {unresolved} unresolved")
    if unresolved:
        print("  fill the blanks in before using it -- an unmatched file "
              "would otherwise drop out of the BLAST")


RC = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn",
                   "TGCAYRMKVBHDNtgcayrmkvbhdn")


def read_fasta(path):
    recs, name, seq = [], None, []
    for line in open(path, encoding="utf-8", errors="replace"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            name, seq = line[1:], []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def orient_to_reference(query, reference, a, workdir):
    """Reverse-complement each amplicon whose best hit to the reference is on
    the minus strand, so every amplicon runs in the reference's direction.

    This is what the frozen tables encode: of their 83 queries not one aligns
    to MFS1 only on the minus strand, so the amplicons were oriented to the
    reference before being searched.  The consensus files on disk are not all
    in that orientation, and which ones differ is not recorded anywhere -- but
    it does not need to be, because the reference decides it.
    """
    db = os.path.join(workdir, "orient_ref.fa")
    shutil.copy(reference, db)
    subprocess.run(["makeblastdb", "-in", db, "-dbtype", "nucl"],
                   check=True, capture_output=True)
    res = subprocess.run(
        ["blastn", "-task", a.task, "-query", query, "-db", db,
         "-evalue", str(a.evalue_mfs1), "-num_threads", str(a.threads),
         "-outfmt", "6 qseqid sstart send bitscore"]
        + (["-dust", "no"] if a.no_dust else []),
        check=True, capture_output=True, text=True)

    best = {}
    for line in res.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 4:
            continue
        q, ss, se, bs = f[0], int(f[1]), int(f[2]), float(f[3])
        if q not in best or bs > best[q][0]:
            best[q] = (bs, ss > se)
    flip = {q for q, (_, minus) in best.items() if minus}

    recs = read_fasta(query)
    nohit = [nm.split()[0] for nm, _ in recs if nm.split()[0] not in best]
    with open(query, "w") as out:
        for nm, seq in recs:
            sid = nm.split()[0]
            body = seq.translate(RC)[::-1] if sid in flip else seq
            out.write(f">{sid}\n{body}\n")
    print(f"  oriented to the reference: {len(flip)} of {len(recs)} "
          f"amplicon(s) reverse-complemented"
          + (f"; {len(nohit)} with no hit left as-is "
             f"({', '.join(nohit[:4])})" if nohit else ""))
    return flip


def need(*tools):
    missing = [t for t in tools if not shutil.which(t)]
    if missing:
        sys.exit(f"not on PATH: {', '.join(missing)}\n"
                 f"  conda install -c bioconda blast")


def blast(query, subject, fields, out, a, workdir, evalue,
          sort=True):
    """blastn of `query` against `subject`, written headerless to `out`.

    A database is built rather than using -subject: the TE library is large
    enough that -subject is slow, and makeblastdb keeps the two runs
    symmetrical so only the subject differs.
    """
    db = os.path.join(workdir, os.path.basename(subject))
    shutil.copy(subject, db)
    subprocess.run(["makeblastdb", "-in", db, "-dbtype", "nucl"],
                   check=True, capture_output=True)
    cmd = ["blastn", "-task", a.task, "-query", query, "-db", db,
           "-evalue", str(evalue), "-max_target_seqs", str(a.max_targets),
           "-num_threads", str(a.threads), "-outfmt", "6 " + fields]
    if a.word_size:
        cmd += ["-word_size", str(a.word_size)]
    if a.no_dust:
        cmd += ["-dust", "no"]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    rows = [l for l in res.stdout.splitlines() if l.strip()]
    if sort:
        # BLAST writes hits in database order, so two runs of the same search
        # can differ in row order alone.  Sorting by query, then strongest hit
        # first, makes the table a deterministic function of its inputs, which
        # is what lets a pipeline checksum it.
        def key(line):
            f = line.split("\t")
            try:
                return (f[0], -float(f[11]), f[1], int(f[6]))
            except (IndexError, ValueError):
                return (f[0], 0.0, "", 0)
        rows.sort(key=key)
    with open(out, "w") as fh:
        fh.write("\n".join(rows) + ("\n" if rows else ""))
    return len(rows)


def compare(new, old):
    """Row counts, query sets, and -- when those agree -- whether the rows
    themselves match, in order or merely as a set.

    BLAST emits hits in database order, which depends on how the database was
    built, so a table can be correct and still not be byte-identical.  Order
    alone is not a defect; differing values are.
    """
    def rows(p):
        with open(p) as fh:
            return [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    n, o = rows(new), rows(old)
    qn = {r[0] for r in n}
    qo = {r[0] for r in o}
    same = n == o
    print(f"    rows {len(n)} vs {len(o)}   queries {len(qn)} vs {len(qo)}"
          f"   {'IDENTICAL' if same else 'differs'}")
    if not same and len(n) == len(o):
        sn, so = sorted(map(tuple, n)), sorted(map(tuple, o))
        if sn == so:
            print("      same rows in a different order -> reproduced; "
                  "BLAST orders hits by database, not by query")
            return
        # same alignments, different coordinates?  Everything but the four
        # position columns and the two sequence columns is score and geometry,
        # so if those agree the hits are the same and only the frame differs.
        POS, SEQ = (6, 7, 8, 9), (14, 15)
        def key(r):
            return tuple(v for i, v in enumerate(r)
                         if i not in POS and i not in SEQ)
        if sorted(map(key, sn)) == sorted(map(key, so)):
            print("      the same alignments with different coordinates "
                  "(columns qstart/qend/sstart/send)")
            byk = {}
            for r in so:
                byk.setdefault(key(r), r)
            mirrored = flipped = checked = 0
            for r in sn:
                f = byk.get(key(r))
                if not f:
                    continue
                checked += 1
                try:
                    qlen = int(r[12])
                    qs, qe = int(r[6]), int(r[7])
                    fqs, fqe = int(f[6]), int(f[7])
                    if (qs, qe) == (qlen - fqe + 1, qlen - fqs + 1):
                        mirrored += 1
                    if (int(r[8]) > int(r[9])) != (int(f[8]) > int(f[9])):
                        flipped += 1
                except (ValueError, IndexError):
                    pass
            print(f"      of {checked} matched hit(s): {mirrored} have "
                  f"query coordinates mirrored (qlen - qend + 1), "
                  f"{flipped} changed subject strand")
            if mirrored > checked * 0.8:
                print("      -> the query sequences are reverse-complemented "
                      "relative to the frozen run.  Fig 5e/f place inserts "
                      "from these coordinates, so reorient the consensus\n"
                      "         fastas (or pass --revcomp) before using them.")
            return
        setn, seto = set(sn), set(so)
        print(f"      {len(seto - setn)} row(s) only in the frozen copy, "
              f"{len(setn - seto)} only in this run")
        for r in sorted(seto - setn)[:2]:
            print(f"        frozen: {r[0]}  {r[1]}  pident {r[2]}  "
                  f"len {r[3]}  E {r[10]}")
        for r in sorted(setn - seto)[:2]:
            print(f"        ours  : {r[0]}  {r[1]}  pident {r[2]}  "
                  f"len {r[3]}  E {r[10]}")
        # a shared prefix of fields with differing tails points at the format
        cols = [i for i in range(min(len(sn[0]), len(so[0])))
                if {r[i] for r in sn} != {r[i] for r in so}]
        if cols:
            print(f"      columns that differ: {cols}")
        return
    if not same:
        if qo - qn:
            print(f"      queries only in the frozen copy: "
                  f"{', '.join(sorted(qo - qn)[:6])}")
        if qn - qo:
            print(f"      queries only in this run: "
                  f"{', '.join(sorted(qn - qo)[:6])}")
        if len(n) > len(o):
            print("      more rows than the frozen copy -> raise the "
                  "stringency (lower --evalue, or --max-targets)")
        elif len(n) < len(o):
            print("      fewer rows -> loosen it (raise --evalue, or try "
                  "--task dc-megablast / blastn)")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--amplicons", required=True, nargs="+", metavar="PATH",
                    help="per-isolate consensus fastas: a directory, a glob "
                         "the shell expands, or an explicit list")
    ap.add_argument("--amplicon-glob", default="*.fasta",
                    help="pattern used when --amplicons names a directory")
    ap.add_argument("--id-map", default=None, metavar="TSV",
                    help="sample sheet: consensus file stem -> isolate id. "
                         "Overrides --id-from and is the only way to reproduce "
                         "the frozen tables exactly")
    ap.add_argument("--write-id-map", nargs=2, default=None,
                    metavar=("FROZEN_TSV", "OUT_TSV"),
                    help="draft the sample sheet from a frozen table, then exit")
    ap.add_argument("--id-from", default="header", choices=["header", "stem"],
                    help="qseqid source: the record's own header (default, "
                         "matches the frozen tables) or the file name")
    ap.add_argument("--mfs1-ref",
                    help="mfs1_atg_plus2000.fasta (subject MFS1_IPO323)")
    ap.add_argument("--te-library",
                    help="ZymTri_2023 curated TE library fasta")
    ap.add_argument("--out", help="output directory")
    ap.add_argument("--task", default="blastn",
                    choices=["blastn", "megablast", "dc-megablast"])
    ap.add_argument("--evalue-te", default=10, type=float,
                    help="e-value for the TE-library BLAST; 10 is the BLAST "
                         "default and reproduces the frozen table's row count")
    ap.add_argument("--evalue-mfs1", default=1e-20, type=float,
                    help="e-value for the MFS1-reference BLAST, which was run "
                         "more stringently than the TE one")
    ap.add_argument("--word-size", default=None, type=int)
    ap.add_argument("--max-targets", default=500, type=int)
    ap.add_argument("--orient-to-ref", action="store_true",
                    help="reverse-complement each amplicon whose best hit to "
                         "the MFS1 reference is on the minus strand, so all "
                         "run in the reference's direction (what the frozen "
                         "tables encode)")
    ap.add_argument("--revcomp", action="store_true",
                    help="reverse-complement every amplicon before the BLAST; "
                         "use when the comparison reports mirrored query "
                         "coordinates")
    ap.add_argument("--no-dust", action="store_true",
                    help="-dust no; repeats are the signal here, so masking "
                         "them is usually wrong for a TE search")
    ap.add_argument("--no-sort", action="store_true",
                    help="keep BLAST's own row order; by default rows are "
                         "sorted by query and bitscore so the table is "
                         "reproducible byte for byte")
    ap.add_argument("--threads", default=4, type=int)
    ap.add_argument("--compare", default=None, metavar="DIR",
                    help="directory holding the frozen tables to check against")
    a = ap.parse_args()

    if a.write_id_map:
        write_id_map(a.amplicons, a.amplicon_glob, *a.write_id_map)
        return

    for opt in ("mfs1_ref", "te_library", "out"):
        if not getattr(a, opt):
            sys.exit(f"--{opt.replace('_', '-')} is required to run the BLAST")
    need("blastn", "makeblastdb")
    a.mfs1_ref = os.path.expanduser(a.mfs1_ref)
    a.te_library = os.path.expanduser(a.te_library)
    for p in (a.mfs1_ref, a.te_library):
        if not os.path.exists(p):
            sys.exit(f"not found: {p}")
    os.makedirs(a.out, exist_ok=True)

    subjects = {"mfs1_ref": a.mfs1_ref, "te_library": a.te_library}
    with tempfile.TemporaryDirectory() as workdir:
        query = os.path.join(workdir, "amplicons.fa")
        collect_amplicons(a.amplicons, a.amplicon_glob, query,
                          a.id_from,
                          load_id_map(a.id_map) if a.id_map else None,
                          a.revcomp)
        if a.orient_to_ref:
            orient_to_reference(query, a.mfs1_ref, a, workdir)
        for name, (fields, which, ekey) in TARGETS.items():
            dest = os.path.join(a.out, name)
            ev = getattr(a, ekey)
            n = blast(query, subjects[which], fields, dest, a,
                      workdir, ev, not a.no_sort)
            print(f"  (-evalue {ev})")
            print(f"{name}: {n} hit(s)")
            if a.compare:
                old = os.path.join(a.compare, name)
                if os.path.exists(old):
                    compare(dest, old)
                else:
                    print(f"    no frozen copy at {old}")


if __name__ == "__main__":
    main()
