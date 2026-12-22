"""How far the drug ranking moves between two random tie-breaking states.

Design
------
`srges_tie_propagation.py` writes, per cancer, the per-drug sRGES obtained from
two independent random tie-breaking states of the per-instance step. This script
turns those values into ranking statistics, which is the level at which a
repurposing candidate is selected: drugs are ordered from the most negative
sRGES (strongest predicted reversal) and the two orderings are compared by rank
displacement and by membership of the top of the list.

Inputs
------
other_outputs/srges_tie_propagation_<cancer>.tsv

Outputs
-------
other_outputs/srges_tie_rank_shift.tsv   one row per cancer

Usage
-----
    python src/srges_tie_rank_shift.py

Conventions
-----------
sRGES is dimensionless and keeps the Chen sign convention, so rank 1 is the most
negative score. Ranks are competition-free: ties take the mean rank.
"""

from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
CANCERS = ["LIHC", "BRCA", "COAD"]
TOP_K = (10, 50, 100, 500)
SHIFT_THRESHOLDS = (1, 10, 100)
DIFF_THRESHOLDS = (0.001, 0.01, 0.05)


def main():
    rows = []
    for cancer in CANCERS:
        t = pd.read_csv(OOUT_DIR / f"srges_tie_propagation_{cancer}.tsv",
                        sep="\t")
        ra = t["sRGES_state_A"].rank(method="average")
        rb = t["sRGES_state_B"].rank(method="average")
        shift = (ra - rb).abs()
        diff = (t["sRGES_state_A"] - t["sRGES_state_B"]).abs()
        row = {
            "cancer": cancer,
            "n_drugs": len(t),
            "mean_instances_per_drug": float(t["n"].mean()),
            "median_rank_shift": float(shift.median()),
            "mean_rank_shift": float(shift.mean()),
            "max_rank_shift": float(shift.max()),
        }
        for s in SHIFT_THRESHOLDS:
            row[f"n_drugs_rank_shift_gt_{s}"] = int((shift > s).sum())
        for d in DIFF_THRESHOLDS:
            row[f"n_drugs_abs_diff_gt_{d}"] = int((diff > d).sum())
        for k in TOP_K:
            top_a = set(t.nsmallest(k, "sRGES_state_A").index)
            top_b = set(t.nsmallest(k, "sRGES_state_B").index)
            row[f"top{k}_overlap"] = len(top_a & top_b) / k
            row[f"top{k}_identical_order"] = bool(np.array_equal(
                t.nsmallest(k, "sRGES_state_A").index.to_numpy(),
                t.nsmallest(k, "sRGES_state_B").index.to_numpy()))
        rows.append(row)
        print(f"  {cancer}: median rank shift {row['median_rank_shift']:.1f}, "
              f"max {row['max_rank_shift']:.0f}, "
              f"drugs moving >100 ranks {row['n_drugs_rank_shift_gt_100']}")

    table = pd.DataFrame(rows)
    table.to_csv(OOUT_DIR / "srges_tie_rank_shift.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(table.to_string(index=False))
    print(f"\nwritten: {OOUT_DIR / 'srges_tie_rank_shift.tsv'}")


if __name__ == "__main__":
    main()
