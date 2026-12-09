#!/usr/bin/env python3
"""Prepare post-evolution ChIP replicate correlations for Supplementary Figure 12."""

import os

import pandas as pd


def main():
    wp2 = os.environ.get("WP2_ROOT", "/Users/iglavinchesk/WP2")
    local_out = os.environ.get("LOCAL_OUT", os.path.join(wp2, "FINAL/local/out"))
    source = os.path.join(wp2, "data/08_ChIPseq/FINAL/qc/2wtParent/per_mark_corr/corr_depthnorm_matrix.tsv")
    output = os.path.join(local_out, "CHIP/IPO323_postevol_corr.tsv")

    correlations = pd.read_csv(source, sep="\t")
    for suffix in ("i", "j"):
        sample_parts = correlations[f"sample_{suffix}"].str.rsplit(" ", n=1)
        correlations[f"line_{suffix}"] = "IPO323_" + sample_parts.str[0]
        correlations[f"rep_{suffix}"] = sample_parts.str[1]
    correlations["same_line"] = correlations.line_i == correlations.line_j
    os.makedirs(os.path.dirname(output), exist_ok=True)
    correlations.to_csv(output, sep="\t", index=False, float_format="%.5g")
    print(f"{len(correlations)} sample pairs -> {output}")


if __name__ == "__main__":
    main()
