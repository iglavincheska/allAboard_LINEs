#!/usr/bin/env python3
"""
Derive the figure -> producing-rule mapping from the scripts themselves.

The hand-written FIGURES / FIG_SOURCES dicts in the Snakefile went stale the
moment the figures were renumbered: its "SuppFig5" is today's SuppFig6, and
Fig 5 was never added at all.  Rather than hand-edit fifteen entries against
renamed files, derive them:

  * every PART rule in the Snakefile declares its outputs, so the basename of
    each upstream file maps to the rule that writes it;
  * every figure script names the upstream files it reads as string literals;
  * the intersection is what that figure depends on.

Prints the derived mapping and, with --write, the Snakefile section.
"""
import argparse
import ast
import os
import re
import sys
from collections import defaultdict

DATA_EXT = (".tsv", ".csv", ".txt", ".fa", ".fasta", ".bed", ".gz", ".paf",
            ".nwk", ".gff", ".gff3", ".gtf", ".bw", ".xlsx", ".hmm")
FIGNAME = re.compile(r"^(Supp)?Fig\d+")
# the supplementary tables are produced by their own scripts and by
# SuppTables.py; they consume out/ exactly as the figures do, so the
# prune question cannot be answered from the figures alone
TABNAME = re.compile(r"^(F_STable\d+|SuppTables)")


def literals(path):
    """Every string literal in a Python file, with no attempt at evaluation."""
    src = open(path, encoding="utf-8", errors="replace").read()
    out = []
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return out
    for n in ast.walk(tree):
        if isinstance(n, ast.Constant) and isinstance(n.value, str):
            out.append(n.value)
        elif isinstance(n, ast.JoinedStr):          # f-string: keep the parts
            for v in n.values:
                if isinstance(v, ast.Constant) and isinstance(v.value, str):
                    out.append(v.value)
    return out


def snakefile_outputs(path):
    """basename -> producing rule, from `snakemake --summary` output.

    Parsing the Snakefile by hand does not work: its output lists are built
    from f-strings and comprehensions over {OUT}, so the file names exist only
    after Snakemake has resolved the workflow.  Snakemake already knows the
    answer exactly -- `snakemake --summary` prints one row per output file
    with the rule that makes it -- so consume that instead of guessing.

        snakemake --summary > summary.tsv

    Columns: output_file, date, rule, ... (tab separated, one header line).
    """
    own = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        head = fh.readline()
        if "output_file" not in head:
            sys.exit(f"{path} does not look like `snakemake --summary` output "
                     f"(first line: {head[:60]!r}).\n"
                     f"Produce it with:  snakemake --summary > summary.tsv")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or not f[0]:
                continue
            own.setdefault(os.path.basename(f[0]), f[2] or "(unknown rule)")
    return own


def rulegraph_edges(path):
    """rule -> set of rules it depends on, from `snakemake --rulegraph` DOT.

    The DOT has one node per rule and an edge per dependency, drawn
    downstream-to-upstream as `child -> parent`.  Node ids are numeric, so
    read the labels first and then resolve the edges.
    """
    text = open(path, encoding="utf-8", errors="replace").read()
    label = dict(re.findall(r'(\d+)\[label\s*=\s*"([^"\\]+)', text))
    edges = defaultdict(set)
    for a_, b_ in re.findall(r"(\d+)\s*->\s*(\d+)", text):
        src, dst = label.get(a_), label.get(b_)
        if src and dst:
            edges[dst].add(src)      # dst depends on src
    return edges


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--figures", default="figures")
    ap.add_argument("--summary", default="summary.tsv",
                    help="output of `snakemake --summary`")
    ap.add_argument("--rulegraph", default=None, metavar="DOT",
                    help="output of `snakemake --rulegraph`")
    ap.add_argument("--write", metavar="FILE", default=None)
    a = ap.parse_args()

    produced = snakefile_outputs(a.summary)
    print(f"workflow declares {len(produced)} output file(s) "
          f"across {len(set(produced.values()))} rule(s)\n")

    def order(f):
        m = re.search(r"(\d+)", f)
        return (f.startswith("F_STable") or f.startswith("SuppTables"),
                f.startswith("Supp") and not f.startswith("SuppTables"),
                int(m.group(1)) if m else 0)

    scripts = sorted((f for f in os.listdir(a.figures)
                      if f.endswith(".py")
                      and (FIGNAME.match(f) or TABNAME.match(f))), key=order)

    deps, unknown = {}, defaultdict(list)
    for f in scripts:
        fig = f[:-3]
        reads = set()
        for s in literals(os.path.join(a.figures, f)):
            b = os.path.basename(s)
            if not b.endswith(DATA_EXT):
                continue
            if " " in b or len(b) > 80:      # an error message, not a path
                continue
            if FIGNAME.match(b) or TABNAME.match(b):   # own source-data name
                continue
            if b in produced:
                reads.add(b)
            else:
                unknown[fig].append(b)
        by_rule = defaultdict(list)
        for b in sorted(reads):
            by_rule[produced[b]].append(b)
        deps[fig] = dict(by_rule)

    w = max(11, max(len(k) for k in deps) + 1)
    print(f"{'OUTPUT':<{w}} RULES IT DEPENDS ON (derived)")
    print("-" * 78)
    for fig, by_rule in deps.items():
        rules = sorted(by_rule)
        print(f"{fig:<{w}} {', '.join(rules) if rules else '(none found)'}")
    print()
    miss = {k: sorted(set(v)) for k, v in unknown.items() if v}
    if miss:
        print("Upstream names a figure reads that NO rule declares as output:")
        for fig, names in miss.items():
            print(f"  {fig}: {', '.join(names[:6])}"
                  f"{' ...' if len(names) > 6 else ''}")
        print("  (these are either inputs staged outside the workflow, or a\n"
              "   missing rule -- check before trusting the mapping)")

    used = {r for by_rule in deps.values() for r in by_rule}
    allr = {r for r in produced.values() if r != "(unknown rule)"}
    print()
    if not a.rulegraph:
        print("pass --rulegraph to get the prune list: a rule that only feeds\n"
              "another rule is an intermediate, not an orphan, so the set of\n"
              "needed rules has to be closed transitively.")
    else:
        edges = rulegraph_edges(a.rulegraph)
        need, stack = set(used), list(used)
        while stack:                      # walk upstream from the consumers
            r = stack.pop()
            for up in edges.get(r, ()):
                if up not in need:
                    need.add(up)
                    stack.append(up)
        orphan = sorted(r for r in allr - need
                        if not r.startswith("stage_inputs"))
        print(f"needed, directly or transitively: {len(need & allr)} rule(s)")
        print(f"\nrules no figure or table needs, even indirectly ({len(orphan)}):")
        for r in orphan:
            print(f"  {r}")
        print("  -> these are the ones to drop")
        unseen = sorted(r for r in used if r not in edges and r not in allr)
        if unseen:
            print(f"\nconsumed but absent from the rule graph: "
                  f"{', '.join(unseen)}\n  (the graph was built for the "
                  f"targets you gave snakemake -- rules reachable only through\n"
                  f"  the figure rules will be missing)")

    if a.write:
        with open(a.write, "w") as fh:
            fh.write("# Derived by gen_figure_rules.py -- do not hand-edit.\n")
            fh.write("FIGURES = {\n")
            for fig, by_rule in deps.items():
                parts = " + ".join(f"rules.{r}.output" if r.islower()
                                   else r for r in sorted(by_rule))
                fh.write(f'    "{fig}": {parts or "[]"},\n')
            fh.write("}\n")
        print(f"\nwrote {a.write}")


if __name__ == "__main__":
    main()
