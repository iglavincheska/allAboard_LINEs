#!/usr/bin/env python3
"""Drop the phenotyping rows no script in this pipeline reads.

The post-evolution plates carried more than this paper reports: a fifth
strain (ISY92) that appears in no script here, lines evolved at 28 degrees C,
and the evolved lines of 3D7 / IR0126B / IR0148B, of which only the ANCESTORS
are used.  They are read from the inputs and discarded, so the archive would
otherwise deposit another project's phenotyping data alongside this one.

What each consumer keeps, and therefore what this script keeps -- the union,
because ALL.txt has two consumers with different predicates:

  PHENO_01_phenotypes.py   line 150: meta[s]["parent"] or meta[s]["temp"] ==
                           "18C", where meta comes from a regex anchored on
                           ^IPO323 -- so IPO323's two ancestors and its twelve
                           18 C lines, and no other strain
  PHENO_02_..._effect.py   line 196: w.parent & w.base.isin(STRAINS) -- the
                           ancestors of the four study strains, no evolved
                           line at all
  both                     the BLANK wells of every plate, which are the
                           per-plate blank correction

Dropping rows cannot change a result, because both consumers apply these
predicates themselves before any eAUC, ratio, test or BH correction.  That is
an argument, not a proof: verify it by running PHENO_01 and PHENO_02 before
and after and diffing their output TSVs, which must be byte-identical.

Two plate-level aggregates make row removal non-local, and both are asserted
below rather than assumed:
  blank    mean of the BLANK wells per (PlateID, hpi) -- BLANK rows are kept
  hpi_raw  measured from groupby("PlateID").t.transform("min"), the earliest
           timestamp on the plate, so each PlateID must keep a row at that
           timestamp or every remaining hpi on it would shift

ISY92 in the Dec 2023 assay is NOT touched by default.  Its wells are inside
the raw OD405 workbooks, where the only way to remove them is to edit the
instrument output; --drop-og-isy92 removes its rows from the layout metadata
instead, which unlabels the wells but leaves the readings in the workbooks.
That is a decision about data release, not tidiness, so it is opt-in.

Usage:
  python3 PHENO_00_prune_inputs.py --inputs /path/to/input_data [--dry-run]
"""
import argparse
import collections
import csv
import os
import re
import shutil
import sys

STRAINS = ("IPO323", "3D7", "IR0126B", "IR0148B")

# PHENO_01.parse_iv
IV = re.compile(r"^IPO323(_WT|\+dim2)_(parent|(18C|28C)_R(\d)(?:_(SC\d+))?)$")
# PHENO_01.parse_key, the Rmd join key
KEY = re.compile(r"^IPO323_([+-])dim2_(18C|28C)_(T27|SC\d+)_(\d)$")

# ALL.txt is headerless; these are the names PHENO_01 and PHENO_02 give it
ALL_COLS = ["date", "hour", "name", "Row", "Col", "OD405", "names",
            "Plate", "PlateID", "HPI"]


def normalise_plate_id(pid):
    """The rename both consumers apply before they merge on PlateID:

        a["PlateID"] = a.PlateID.str.replace("_KCL", "_KCl").str.replace("_28G", "_28C")

    ALL.txt spells some plates _KCL and one _28G, and Metadata_plates.txt
    spells them _KCl and _28C.  Comparing the raw string puts 13628 rows of
    real KCl and 28 C readings outside the scope test and deletes them, which
    would change eAUC_KCl and eAUC_28C.  Normalise first, exactly as the
    consumers do."""
    return pid.replace("_KCL", "_KCl").replace("_28G", "_28C")


def layout(root):
    """Where the phenotyping inputs sit.

    Two shapes occur.  The archive keeps them part-relative, under PART1/ and
    PART4/, because that is how input_manifest.txt addresses them.  The
    stage_inputs_PART* rules then merge the parts into one tree and point
    WP2_ROOT at it, which is the shape the scripts themselves see -- PART1
    contributes 0_rawData/OGparents and the OGparents_* metadata, PART4
    contributes 2_input/ALL.txt, 3_calibrations and the Metadata_* files, and
    they do not collide.  Verifying against the merged shape is what proves
    the prune neutral, so both are accepted."""
    if os.path.isdir(os.path.join(root, "PART4")):
        return dict(kind="part-relative", iv=f"{root}/PART4/0_invitro_postevol/1_data",
                    planta=f"{root}/PART4/1_inplanta_postevol/2_results",
                    ec50=f"{root}/PART4/2_ec50_postevol/1_data/4_output",
                    og=f"{root}/PART1/0_invitro_postevol/1_data/4_metadata")
    if os.path.isdir(os.path.join(root, "0_invitro_postevol")):
        return dict(kind="merged (WP2_ROOT)", iv=f"{root}/0_invitro_postevol/1_data",
                    planta=f"{root}/1_inplanta_postevol/2_results",
                    ec50=f"{root}/2_ec50_postevol/1_data/4_output",
                    og=f"{root}/0_invitro_postevol/1_data/4_metadata")
    raise SystemExit(f"ERROR: {root} holds neither PART4/ nor 0_invitro_postevol/")


def classify(strain):
    """Why a strain is kept, or None when nothing reads it."""
    if strain == "BLANK":
        return "BLANK: the per-plate blank correction"
    if strain in ("X", "0", "NA", ""):
        return None                       # placeholder wells, dropped by both
    m = IV.match(strain)
    if m and (m.group(2) == "parent" or m.group(3) == "18C"):
        return "PHENO_01: IPO323 ancestor or 18 C line"
    if strain.endswith("_parent") and any(strain.startswith(b) for b in STRAINS):
        return "PHENO_02: ancestor of a study strain"
    return None


def reason_dropped(strain):
    if strain in ("X", "0", "NA", ""):
        return "placeholder well"
    if strain.startswith("ISY92"):
        return "ISY92: a strain no script in this pipeline reads"
    if "_28C_" in strain or strain.endswith("_28C"):
        return "evolved at 28 C"
    return "evolved line of a strain whose ancestor only is used"


def report(counter, label):
    print(f"    {label}:")
    for why, n in sorted(counter.items(), key=lambda kv: -kv[1]):
        print(f"      {n:5}  {why}")


def write_rows(path, rows, header, dry):
    if dry:
        return
    tmp = path + ".pruned"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t" if path.endswith(".txt") else ",",
                       lineterminator="\n")
        if header is not None:
            w.writerow(header)
        w.writerows(rows)
    shutil.move(tmp, path)


def prune_all_txt(root, L, dry, drop_fungicide):
    """ALL.txt is an aggregate of every plate ever read on this project: the
    24 post-evolution PlateIDs, the *_Cali calibration plates, and the Dec
    2023 OGparents plates (P1_*, P2_*).  Both consumers open it with
    a.merge(plates, on=["PlateID","Plate"]) against Metadata_plates.txt, an
    INNER merge listing only the 24, so everything else is discarded there --
    and nothing else reads this file (PHENO_00 reads the OGparents workbooks
    directly, calibrations come from 3_calibrations/calibrations.txt).  So a
    row is in scope only if its (PlateID, Plate) is in Metadata_plates.txt,
    and within scope only if its well maps to a strain something reads."""
    iv = L["iv"]
    all_txt = f"{iv}/2_input/ALL.txt"
    meta = f"{iv}/4_metadata/Metadata_strains.txt"
    plates_f = f"{iv}/4_metadata/Metadata_plates.txt"
    for p in (all_txt, meta, plates_f):
        if not os.path.isfile(p):
            print(f"  SKIP {os.path.relpath(p, root)}: not present")
            return

    with open(plates_f, newline="") as fh:
        in_scope = {(r["PlateID"], r["Plate"])
                    for r in csv.DictReader(fh, delimiter="\t")}
    print(f"\n  {os.path.relpath(plates_f, root)}: {len(in_scope)} PlateIDs "
          f"are read by PHENO_01 / PHENO_02")

    print(f"\n  {os.path.relpath(meta, root)}")
    with open(meta, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        mfields, mrows = r.fieldnames, list(r)
    well, keep_meta = {}, []
    kept_m, drop_m = collections.Counter(), collections.Counter()
    for row in mrows:
        s = (row["Strain"] or "").strip()
        well[(row["Plate"], row["Row"], str(row["Col"]).strip())] = s
        why = classify(s)
        if why:
            kept_m[why] += 1
            keep_meta.append([row[c] for c in mfields])
        else:
            drop_m[reason_dropped(s)] += 1
    print(f"    {len(keep_meta)} of {len(mrows)} layout rows kept")
    report(kept_m, "kept")
    report(drop_m, "dropped")

    print(f"\n  {os.path.relpath(all_txt, root)}")
    keep_rows = []
    first_before, first_after = {}, {}
    out_of_scope = collections.Counter()
    dropped_in_scope = collections.Counter()
    total = 0
    with open(all_txt, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < len(ALL_COLS):
                continue
            total += 1
            d = dict(zip(ALL_COLS, row))
            pid, plate = normalise_plate_id(d["PlateID"]), d["Plate"]
            if (pid, plate) not in in_scope:
                fungicide = any(k in pid.upper() for k in ("BIX", "PROP", "PROR"))
                if fungicide and not drop_fungicide:
                    keep_rows.append(row)          # raw basis of the EC50 column
                    out_of_scope["fungicide plate, KEPT (--drop-fungicide-plates "
                                 "to remove)"] += 1
                    continue
                kind = ("calibration plate" if "Cali" in pid
                        else "Dec 2023 OGparents plate" if plate in ("P1", "P2")
                        else f"fungicide plate ({pid})" if fungicide
                        else f"plate absent from Metadata_plates.txt ({pid})")
                out_of_scope[kind] += 1
                continue
            stamp = (d["date"], d["hour"])
            first_before[pid] = min(first_before.get(pid, stamp), stamp)
            s = well.get((plate, d["Row"], str(d["Col"]).strip()))
            if s is not None and classify(s):
                keep_rows.append(row)
                first_after[pid] = min(first_after.get(pid, stamp), stamp)
            else:
                dropped_in_scope[reason_dropped(s) if s is not None
                                 else "well absent from the layout"] += 1
    print(f"    {len(keep_rows)} of {total} reading rows kept")
    report(out_of_scope, "dropped, outside the plates either consumer reads")
    report(dropped_in_scope, "dropped, on a plate that is read")

    bad = [p for p, t_ in first_before.items() if first_after.get(p) != t_]
    if bad:
        print("    ABORT: these PlateIDs would lose their earliest reading, "
              "which would shift every hpi on them:")
        for p in bad[:10]:
            print(f"      {p}: was {first_before[p]}, would be {first_after.get(p)}")
        sys.exit(1)
    print(f"    all {len(first_before)} plates in scope keep their earliest "
          f"reading -> every hpi unchanged")

    write_rows(all_txt, keep_rows, None, dry)
    write_rows(meta, keep_meta, mfields, dry)


def prune_by_join_key(path, root, dry):
    if not os.path.isfile(path):
        print(f"  SKIP {os.path.relpath(path, root)}: not present")
        return
    print(f"\n  {os.path.relpath(path, root)}")
    with open(path, newline="") as fh:
        r = csv.DictReader(fh)
        fields, rows = r.fieldnames, list(r)
    if "join_key" not in (fields or []):
        print("    SKIP: no join_key column")
        return
    keep, drop = [], collections.Counter()
    for row in rows:
        m = KEY.match(str(row["join_key"]))
        if m and m.group(2) == "18C":
            keep.append([row[c] for c in fields])
        else:
            drop[reason_dropped(str(row["join_key"])) if m else "join_key does not parse"] += 1
    print(f"    {len(keep)} of {len(rows)} rows kept")
    report(drop, "dropped")
    write_rows(path, keep, fields, dry)


def prune_og_isy92(root, L, dry):
    base = L["og"]
    for name in ("OGparents_Metadata_strains.txt",
                 "OGparents_Metadata_calib_strains.txt"):
        path = f"{base}/{name}"
        if not os.path.isfile(path):
            print(f"  SKIP {name}: not present")
            continue
        print(f"\n  {os.path.relpath(path, root)}")
        with open(path, newline="") as fh:
            r = csv.DictReader(fh, delimiter="\t")
            fields, rows = r.fieldnames, list(r)
        col = next((c for c in fields if c.strip() == "Strain"), None)
        if col is None:
            print("    SKIP: no Strain column")
            continue
        keep = [[row[c] for c in fields] for row in rows
                if not str(row[col]).strip().startswith("ISY92")]
        print(f"    {len(keep)} of {len(rows)} rows kept "
              f"({len(rows) - len(keep)} ISY92)")
        print("    NOTE: the OD readings of those wells stay in the raw "
              "workbooks; only their labels are removed")
        write_rows(path, keep, fields, dry)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", required=True, help="the input_data directory")
    ap.add_argument("--dry-run", action="store_true",
                    help="report what would go, write nothing")
    ap.add_argument("--drop-fungicide-plates", action="store_true",
                    help="also drop the bixafen / propiconazole plates "
                         "(B2_BIX, B2_PROP, B2_PROR, BF_Bix).  Nothing in the "
                         "pipeline reads them -- EC50 arrives pre-computed in "
                         "merged_eAUC_EC50_per_line.csv -- but they are the "
                         "raw readings behind that column, so they are kept "
                         "by default")
    ap.add_argument("--drop-og-isy92", action="store_true",
                    help="also unlabel the ISY92 wells of the Dec 2023 assay")
    a = ap.parse_args()
    root = os.path.abspath(a.inputs)
    if not os.path.isdir(root):
        raise SystemExit(f"ERROR: no such directory: {root}")
    L = layout(root)
    print(f"pruning phenotyping inputs under {root}"
          + ("  (dry run)" if a.dry_run else ""))
    print(f"  layout: {L['kind']}")

    prune_all_txt(root, L, a.dry_run, a.drop_fungicide_plates)
    prune_by_join_key(f"{L['planta']}/phenotype_source_wide.csv", root, a.dry_run)
    prune_by_join_key(f"{L['ec50']}/merged_eAUC_EC50_per_line.csv", root, a.dry_run)
    if a.drop_og_isy92:
        prune_og_isy92(root, L, a.dry_run)
    else:
        print("\n  Dec 2023 assay: ISY92 left in place (--drop-og-isy92 to "
              "remove its labels)")

    print("\n  the six per-batch in planta CSVs hold no ISY92 and no 28 C "
          "rows -- nothing to prune there")
    print("\nNow verify: run PHENO_01 and PHENO_02 and diff their outputs "
          "against the run on the unpruned inputs.  Byte-identical or stop.")


if __name__ == "__main__":
    main()
