#!/usr/bin/env python3
"""Pickle a TElocal TE index (.locInd) from the stranded locus-level TE GTF (build_TE_locInd.py output).
TElocal only pickle.load()s the --TE file and checks that it ends in .locInd, so the index has to be
built with TElocal's own TEfeatures.build() - run this with the python of the TElocal env.
  python build_TElocal_index.py --te-gtf X.TE.stranded.locInd.gtf --out X.TE.stranded.locInd"""
import argparse, pickle, sys
from TElocal_Toolkit.TEindex import TEfeatures
ap = argparse.ArgumentParser(); ap.add_argument("--te-gtf", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
if not a.out.endswith(".locInd"):
    sys.exit("ERROR: --out must end in .locInd (TElocal checks the extension)")
te = TEfeatures(); te.build(a.te_gtf)
with open(a.out + ".tmp", "wb") as fh:
    pickle.dump(te, fh)
import os; os.replace(a.out + ".tmp", a.out)
print(f"{a.out}: {te.numInstances()} TE instances")
