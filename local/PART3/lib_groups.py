"""Old passenger subgroups of the IPO323 WT parent, from the RNA_02 copy table (one definition for every PART3 script).

Source   local/out/RNA/IPO323_TE_copies_expression.tsv (RNA_02): group, expressed_WT, expressed_dim2 (>= 1 CPM in
         >= 2 of 3 replicates, TElocal) and passenger_5mC_class (expressed passengers with a Δ5mC: silenced = Δ5mC
         (+dim2 - WT) > 10 points, escaped = <= 10 points).
Groups   passenger: not expressed           = passenger copy, expressed in neither genotype
         passenger: expressed, 5mC gain     = passenger_5mC_class == "silenced"
         passenger: expressed, no 5mC gain  = passenger_5mC_class == "escaped"
         None                               = expressed passenger without a Δ5mC (< 5 CpGs in a genotype), or a copy
                                              that is not in the RNA_02 table: left out of the passenger subgroups
Copy ids are the Earl Grey ids of the WT parent (ZYMTRI_2023_FAMILY_<n>_<chrom>_<start>_<end>), as in MAP_01.
"""
import os
import pandas as pd

WP2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
LOCAL_OUT = os.environ.get("LOCAL_OUT", f"{WP2}/FINAL/local/out")
RNA_COPIES = os.path.join(LOCAL_OUT, "RNA", "IPO323_TE_copies_expression.tsv")
NOT_EXPR, GAIN, NOGAIN = ("passenger: not expressed", "passenger: expressed, 5mC gain",
                          "passenger: expressed, no 5mC gain")
SUBGROUPS = [NOT_EXPR, GAIN, NOGAIN]
_CACHE = {}


def subgroups():
    """dict copy id -> subgroup (or None) for every passenger copy of the RNA_02 table."""
    if "d" not in _CACHE:
        t = pd.read_csv(RNA_COPIES, sep="\t", dtype={"family": str})
        t = t[t.group == "passenger"]
        expr = t.expressed_WT.astype(bool) | t.expressed_dim2.astype(bool)
        cls = t.passenger_5mC_class.fillna("")
        sub = [NOT_EXPR if not e else GAIN if c == "silenced" else NOGAIN if c == "escaped" else None
               for e, c in zip(expr, cls)]
        _CACHE["d"] = dict(zip(t["copy"], sub))
        n = pd.Series(sub).value_counts(dropna=False)
        print("  passenger subgroups (RNA_02): " + ", ".join(f"{k} {v}" for k, v in n.items()))
    return _CACHE["d"]


def subgroup(copy_id):
    return subgroups().get(copy_id)


def subgroup_of(copies):
    """Series of subgroups (None where not assigned) for an iterable of copy ids."""
    d = subgroups()
    return pd.Series([d.get(c) for c in copies], dtype=object)
