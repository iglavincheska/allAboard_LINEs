#!/usr/bin/env python3
"""
Work out which source-data table feeds which panel, from the scripts.

Panel letters in filenames are historical: panels have been removed and
relettered, so Fig3d_*.tsv may now feed panel e, and SuppFig8's tables are
named for SuppFig7.  The authority is the script -- its panel registry says
what letter a panel carries now, and the panel's function says which tables
it reads.

    python3 map_panels.py
    python3 map_panels.py --only Fig2,SuppFig8

Writes PANEL_MAP.tsv: figure, panel, file, how it was found, and whether the
name still matches the panel that reads it.
"""
import argparse
import ast
import os
import re
import sys
from collections import defaultdict

PAGE_REGS = ("PAGE_PANELS", "PANELS")
EXTRA_REGS = ("EXTRA", "EXTRAS", "EXTRA_PANELS")
DATA_EXT = (".tsv", ".csv", ".txt", ".gz", ".xlsx")
NAME_TAG = re.compile(r"^((?:Supp)?Fig\d+)([a-z]{1,4})?(?=_|\.)", re.I)
NOT_PANELS = {"old"}


def dict_of(tree, names):
    """First dict assigned to any of `names`: key -> first Name in the value."""
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign) and isinstance(n.value, ast.Dict):
            for t in n.targets:
                if isinstance(t, ast.Name) and t.id in names:
                    out = {}
                    for k, v in zip(n.value.keys, n.value.values):
                        if not isinstance(k, ast.Constant):
                            continue
                        fn = next((x.id for x in ast.walk(v)
                                   if isinstance(x, ast.Name)), None)
                        out[k.value] = fn
                    return out, t.id
    return {}, None


def files_of(tree):
    """key -> filename, from FILES plus later FILES[...] assignments."""
    out = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign):
            for t in n.targets:
                if (isinstance(t, ast.Name) and t.id == "FILES"
                        and isinstance(n.value, ast.Dict)):
                    for k, v in zip(n.value.keys, n.value.values):
                        if isinstance(k, ast.Constant) and isinstance(v, ast.Constant):
                            out[k.value] = v.value
            # FILES["a"], FILES["b"] = "x", "y"
            tg = []
            for t in n.targets:
                tg.extend(t.elts if isinstance(t, ast.Tuple) else [t])
            subs = [t for t in tg if isinstance(t, ast.Subscript)
                    and isinstance(t.value, ast.Name) and t.value.id == "FILES"
                    and isinstance(t.slice, ast.Constant)]
            if subs:
                vals = (n.value.elts if isinstance(n.value, ast.Tuple)
                        else [n.value])
                for t, v in zip(subs, vals):
                    if isinstance(v, ast.Constant) and isinstance(v.value, str):
                        out[t.slice.value] = v.value
    return out


def functions(tree):
    return {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}


def called(fn, defs, seen=None):
    """Transitive set of module-level functions reachable from fn."""
    seen = seen if seen is not None else set()
    for n in ast.walk(fn):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name):
            nm = n.func.id
            if nm in defs and nm not in seen:
                seen.add(nm)
                called(defs[nm], defs, seen)
    return seen


def strings_in(fn):
    return {n.value for n in ast.walk(fn)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)}


def panel_of(name):
    m = NAME_TAG.match(name)
    tok = (m.group(2) or "") if m else ""
    return ("" if tok.lower() in NOT_PANELS else tok.lower()), (m.group(1) if m else "")


def build_map(scripts_dir, only=""):
    """(rows, summary) for every figure script in `scripts_dir`.

    rows: figure, panel, file, found_via, name_matches.  `panel` is a page
    panel's letter, "(extra <key>)" for a diagnostic, or "(unused)" for a
    table the script declares that no function reads.
    """
    a = argparse.Namespace(scripts=scripts_dir, only=only)
    want = {w.strip() for w in a.only.split(",") if w.strip()}
    scripts = sorted((f for f in os.listdir(a.scripts)
                      if re.fullmatch(r"(?:Supp)?Fig\d+\.py", f)),
                     key=lambda s: (len(s), s))
    rows, summary = [], []

    for sf in scripts:
        fig = sf[:-3]
        if want and fig not in want:
            continue
        try:
            tree = ast.parse(open(os.path.join(a.scripts, sf),
                                  encoding="utf-8").read())
        except SyntaxError as e:
            print(f"  {fig}: unparsable ({e})")
            continue
        page, page_reg = dict_of(tree, PAGE_REGS)
        extra, _ = dict_of(tree, EXTRA_REGS)
        files = files_of(tree)
        defs = functions(tree)
        key_of = {v: k for k, v in files.items()}

        if not page:
            summary.append((fig, "no panel registry found", "", ""))
            continue

        seen_files = set()
        for letter, fname in page.items():
            fn = defs.get(fname)
            if fn is None:
                continue
            reach = {fname} | called(fn, defs)
            lits = set()
            for nm in reach:
                lits |= strings_in(defs[nm])
            # a literal is either a FILES key or a filename outright
            hit = {files[k] for k in lits if k in files}
            hit |= {x for x in lits if x.endswith(DATA_EXT)}
            for f in sorted(hit):
                pl, tag = panel_of(f)
                stale = []
                if tag and tag.lower() != fig.lower():
                    stale.append(f"named for {tag}")
                if pl and pl != str(letter).lower() and str(letter).lower() not in pl:
                    stale.append(f"name says panel {pl}")
                rows.append({"figure": fig, "panel": letter, "file": f,
                             "found_via": ("FILES key" if f in key_of
                                           else "literal"),
                             "name_matches": "" if not stale
                                             else "; ".join(stale)})
                seen_files.add(f)

        # tables only an extra reads, and tables nothing reads
        for letter, fname in extra.items():
            fn = defs.get(fname)
            if fn is None:
                continue
            reach = {fname} | called(fn, defs)
            lits = set()
            for nm in reach:
                lits |= strings_in(defs[nm])
            hit = {files[k] for k in lits if k in files}
            hit |= {x for x in lits if x.endswith(DATA_EXT)}
            for f in sorted(hit - seen_files):
                rows.append({"figure": fig, "panel": f"(extra {letter})",
                             "file": f, "found_via": "extra only",
                             "name_matches": "not on the page"})
                seen_files.add(f)

        for f in sorted(set(files.values()) - seen_files):
            rows.append({"figure": fig, "panel": "(unused)", "file": f,
                         "found_via": "FILES key",
                         "name_matches": "declared but no panel reads it"})

        pl = ",".join(sorted(str(k) for k in page))
        summary.append((fig, f"{page_reg}: {pl}", f"{len(files)} declared",
                        f"{len(seen_files)} mapped"))

    return rows, summary


def page_panel_files(scripts_dir):
    """figure -> {filenames a PAGE panel reads}.

    A figure whose registry could not be parsed maps to None, meaning "do not
    assume anything about this one" -- its tables must all be kept.
    """
    rows, summary = build_map(scripts_dir)
    parsed = {s[0] for s in summary if s[1].startswith(("PANELS", "PAGE_PANELS"))}
    out = {}
    for r in rows:
        fig, panel = r["figure"], str(r["panel"])
        if fig not in parsed:
            continue
        if panel.startswith("(") :          # (extra ...) or (unused)
            out.setdefault(fig, set())
            continue
        out.setdefault(fig, set()).add(r["file"])
    for s in summary:
        if s[0] not in parsed:
            out[s[0]] = None
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scripts", default=here)
    ap.add_argument("--out", default=None)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = a.out or os.path.join(a.scripts, "_reorg", "PANEL_MAP.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rows, summary = build_map(a.scripts, a.only)

    import csv
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "figure", "panel", "file", "found_via", "name_matches"])
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"{'FIGURE':<12}{'PAGE PANELS':<34}{'FILES':<14}MAPPED")
    print("-" * 78)
    for s in summary:
        print(f"{s[0]:<12}{s[1]:<34}{s[2]:<14}{s[3]}")
    n_stale = sum(1 for r in rows if r["name_matches"]
                  and r["panel"] not in ("(unused)",)
                  and not r["panel"].startswith("(extra"))
    print("-" * 78)
    print(f"{len(rows)} mapping(s); {n_stale} file name(s) disagree with the "
          f"panel that reads them")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
