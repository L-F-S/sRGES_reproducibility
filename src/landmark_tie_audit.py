"""Quantify the tied z-scores in the landmark expression matrix published with
Chen 2017, which are what a random tie-breaking rank exposes.

Design
------
`lincs_signatures_cmpd_landmark.RData` holds one z-score column per LINCS
signature over the 978 landmark genes. The stored values are rounded and
clipped, so a column contains repeated values; a gene whose value is repeated
has no determined rank. Every column of the matrix is audited, and for each one
the script counts

  n_tied_values   genes whose z-score is shared with at least one other gene
  n_tie_groups    distinct values carried by more than one gene
  max_group_size  largest number of genes sharing one value
  n_tied_at_clip  tied genes sitting at the extreme value of the stored range

The storage precision and the clipping bound are measured rather than assumed:
the number of decimals is the smallest d for which every value equals its own
rounding to d decimals, and the clip is the largest absolute value attained.

Inputs
------
LANDMARK_RDATA below: the matrix as distributed in the authors' data archive.

Outputs
-------
other_outputs/landmark_tie_audit_summary.tsv      one row, matrix-wide figures
other_outputs/landmark_tie_audit_per_column.tsv   one row per signature

Usage
-----
Run with an interpreter that has pandas, numpy and pyreadr:

    python src/landmark_tie_audit.py

Conventions
-----------
z-scores are dimensionless. A tie is exact equality of the stored double, which
is what `rank()` sees.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

# --- paths and parameters ---------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
LANDMARK_RDATA = Path(
    "/home/signorini/data/BinChen2017/data/data/raw/lincs/"
    "lincs_signatures_cmpd_landmark.RData"
)

MAX_DECIMALS = 10


def measure_storage(values):
    """Smallest number of decimals that leaves every value unchanged, and the
    largest absolute value present."""
    decimals = None
    for d in range(MAX_DECIMALS + 1):
        if np.array_equal(np.round(values, d), values):
            decimals = d
            break
    return decimals, float(np.max(np.abs(values)))


def audit_column(col, clip):
    vals, counts = np.unique(col, return_counts=True)
    tied_counts = counts[counts > 1]
    tied_vals = vals[counts > 1]
    at_clip = np.isclose(np.abs(tied_vals), clip)
    return (
        int(tied_counts.sum()),
        int(tied_vals.size),
        int(tied_counts.max()) if tied_counts.size else 0,
        int(tied_counts[at_clip].sum()),
    )


def main():
    OOUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[load] {LANDMARK_RDATA}")
    mat = pyreadr.read_r(str(LANDMARK_RDATA))["lincs_signatures"]
    n_genes, n_signatures = mat.shape
    print(f"       {n_genes} genes x {n_signatures} signatures")

    values = mat.to_numpy()
    decimals, clip = measure_storage(values)
    print(f"       stored to {decimals} decimals, largest |z| = {clip}")

    stats = np.empty((n_signatures, 4), dtype=np.int64)
    for k in range(n_signatures):
        stats[k] = audit_column(values[:, k], clip)

    per_col = pd.DataFrame(
        stats,
        columns=["n_tied_values", "n_tie_groups", "max_group_size",
                 "n_tied_at_clip"],
    )
    per_col.insert(0, "id", [str(c) for c in mat.columns])
    per_col.insert(1, "n_genes", n_genes)
    per_col.to_csv(OOUT_DIR / "landmark_tie_audit_per_column.tsv",
                   sep="\t", index=False)

    tied = per_col["n_tied_values"]
    summary = pd.DataFrame([{
        "n_genes": n_genes,
        "n_signatures": n_signatures,
        "stored_decimals": decimals,
        "clip_abs_value": clip,
        "n_columns_with_ties": int((tied > 0).sum()),
        "frac_columns_with_ties": float((tied > 0).mean()),
        "mean_tied_values_per_column": float(tied.mean()),
        "median_tied_values_per_column": float(tied.median()),
        "min_tied_values_per_column": int(tied.min()),
        "max_tied_values_per_column": int(tied.max()),
        "mean_tie_groups_per_column": float(per_col["n_tie_groups"].mean()),
        "max_group_size": int(per_col["max_group_size"].max()),
        "total_tied_values": int(tied.sum()),
        "total_tied_at_clip": int(per_col["n_tied_at_clip"].sum()),
        "frac_tied_at_clip": float(per_col["n_tied_at_clip"].sum() / tied.sum()),
        "frac_values_tied": float(tied.sum() / (n_genes * n_signatures)),
    }])
    summary.to_csv(OOUT_DIR / "landmark_tie_audit_summary.tsv",
                   sep="\t", index=False)
    for k, v in summary.iloc[0].items():
        print(f"  {k:32s} {v}")
    print(f"\nwritten: {OOUT_DIR / 'landmark_tie_audit_summary.tsv'}")


if __name__ == "__main__":
    main()
