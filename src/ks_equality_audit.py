"""How close the two K-S terms a and b come on Chen 2017's own inputs, which
decides whether a tie broken one way or the other can flip the sign of ks.

Design
------
`cmap_score_new` sets ks = a when a > b and ks = -b otherwise, so the branch is
taken on the comparison of two maxima:

    a = max_j ( j/s - V_j/r ),   b = max_j ( V_j/r - (j-1)/s )

with V the sorted 1-based positions of the s disease genes of one arm in the
ranking of the r = 978 landmark genes by decreasing z-score. Exact equality
a = b is the case Lamb 2006 leaves undefined. A tie broken differently moves one
position of V by one, which moves a or b by at most 1/r; so a sign flip is
possible exactly when |a - b| is at most that quantum.

For every signature of the published landmark matrix and each of the two arms
of each cancer's disease signature, the script computes a and b and reports how
often they are exactly equal and how often they are within one quantum.
Ties in the z-scores are broken by first occurrence, deterministically, so the
counts describe one realisation of the ranking.

Inputs
------
LANDMARK_RDATA and BC_DISEASE_DATA below: the matrix and the per-cancer
`<cancer>_sig.csv` disease signatures of the authors' data archive.

Outputs
-------
other_outputs/ks_equality_audit.tsv   one row per cancer x arm

Usage
-----
Run with an interpreter that has pandas, numpy and pyreadr:

    python src/ks_equality_audit.py

Conventions
-----------
Positions are 1-based and V is sorted before a and b are taken. z-scores,
a, b and RGES are dimensionless.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

# --- paths and parameters ---------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
BUNDLE = Path("/home/signorini/data/BinChen2017/data/data")
LANDMARK_RDATA = BUNDLE / "raw" / "lincs" / "lincs_signatures_cmpd_landmark.RData"

CANCERS = ["LIHC", "BRCA", "COAD"]
BLOCK = 2000


def disease_arms(cancer, gene_index):
    """Row positions of the up- and down-regulated landmark disease genes."""
    sig = pd.read_csv(BUNDLE / cancer / f"{cancer}_sig.csv")
    sig = sig[sig["landmark"].notna()]
    sig["GeneID"] = sig["GeneID"].astype(str)
    arms = {}
    for arm, mask in (("up", sig["log2FoldChange"] > 0),
                      ("down", sig["log2FoldChange"] < 0)):
        genes = sig.loc[mask, "GeneID"]
        arms[arm] = np.array([gene_index[g] for g in genes])
    return arms


def a_and_b(values, rows):
    """a and b for one arm, over the columns of `values` (genes x signatures)."""
    r = values.shape[0]
    s = len(rows)
    j = np.arange(1, s + 1)[:, None]
    out_a = np.empty(values.shape[1])
    out_b = np.empty(values.shape[1])
    for start in range(0, values.shape[1], BLOCK):
        block = values[:, start:start + BLOCK]
        order = np.argsort(-block, axis=0, kind="stable")
        ranks = np.empty_like(order)
        np.put_along_axis(ranks, order,
                          np.broadcast_to(np.arange(1, r + 1)[:, None],
                                          order.shape), axis=0)
        v = np.sort(ranks[rows, :], axis=0) / r
        out_a[start:start + block.shape[1]] = np.max(j / s - v, axis=0)
        out_b[start:start + block.shape[1]] = np.max(v - (j - 1) / s, axis=0)
    return out_a, out_b


def main():
    OOUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[load] {LANDMARK_RDATA}")
    mat = pyreadr.read_r(str(LANDMARK_RDATA))["lincs_signatures"]
    genes = [str(g) for g in mat.index]
    gene_index = {g: i for i, g in enumerate(genes)}
    values = mat.to_numpy()
    r = values.shape[0]
    quantum = 1.0 / r
    print(f"       {values.shape[0]} genes x {values.shape[1]} signatures")

    rows = []
    for cancer in CANCERS:
        for arm, idx in disease_arms(cancer, gene_index).items():
            a, b = a_and_b(values, idx)
            gap = np.abs(a - b)
            rows.append({
                "cancer": cancer,
                "arm": arm,
                "n_disease_genes": len(idx),
                "n_signatures": values.shape[1],
                "n_a_equals_b": int((gap == 0).sum()),
                "frac_a_equals_b": float((gap == 0).mean()),
                "n_gap_le_quantum": int((gap <= quantum).sum()),
                "frac_gap_le_quantum": float((gap <= quantum).mean()),
                "median_gap": float(np.median(gap)),
                "min_nonzero_gap": float(gap[gap > 0].min()) if (gap > 0).any() else np.nan,
                "quantum": quantum,
            })
            print(f"  {cancer} {arm:4s} n_genes={len(idx):3d} "
                  f"a==b {rows[-1]['n_a_equals_b']:5d} "
                  f"|a-b|<=1/{r} {rows[-1]['n_gap_le_quantum']:5d} "
                  f"median gap {rows[-1]['median_gap']:.4f}")

    table = pd.DataFrame(rows)
    table.to_csv(OOUT_DIR / "ks_equality_audit.tsv", sep="\t", index=False)
    print(f"\nwritten: {OOUT_DIR / 'ks_equality_audit.tsv'}")


if __name__ == "__main__":
    main()
