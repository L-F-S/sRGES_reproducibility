"""Audit the direction of the sRGES change produced by correcting the
dose/time offset indexing, over the whole LIHC drug list.

Design
------
Both cells whose offset changes when the integer indexing is corrected take a
more negative estimate: low dose / long time moves from the "high 6" estimate
to "low 24", and high dose / short time from the near-zero "high 24" estimate
to "high 6". Every drug's summarised score can therefore only become more
negative or stay where it is, and a compound scoring more negative under the
correction carries no information about that compound. What is informative is
the rank, which is competitive: a drug rises only if its own shift exceeds the
shift of the drugs around it.

This script quantifies both halves of that statement from the per-drug table of
the two arms: how many drugs move in each direction in score and in rank, the
median shift, and where the experimentally validated compounds sit relative to
that median.

Inputs
------
other_outputs/srges_lihc_binchen_r_vs_corrected.tsv  per-drug sRGES, rank and
                                                     percentile under both
                                                     offset assignments
VALIDATED, SEPARATE_ENTRY below (pert_iname strings as LINCS spells them)

Outputs
-------
other_outputs/correction_direction_audit.tsv   one row per population statistic
                                               and one per named compound

Usage
-----
    cd /home/signorini/binchen_review/src && \
        PYTHONDONTWRITEBYTECODE=1 \
        /home/signorini/miniforge3/envs/drug_repurposing/bin/python \
        correction_direction_audit.py

Conventions
-----------
sRGES keeps the RGES sign convention: most negative = strongest reversal, so a
negative delta is a stronger predicted reversal and a negative rank delta is a
move towards the head of the list. All sRGES quantities are dimensionless.
"""
from pathlib import Path

import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
OOUT_DIR = PROJECT / "other_outputs"
SRC_TABLE = OOUT_DIR / "srges_lihc_binchen_r_vs_corrected.tsv"

VALIDATED = ["CGK-733", "strophanthidin", "FCCP", "pyrvinium-pamoate"]
SEPARATE_ENTRY = ["pyrvinium"]


def main():
    d = pd.read_csv(SRC_TABLE, sep="\t")
    ds, dr = d["delta_sRGES"], d["delta_rank"]
    median_shift = float(ds.median())

    rows = [
        {"scope": "population", "quantity": "drugs scored",
         "value": len(d), "note": ""},
        {"scope": "population", "quantity": "drugs scoring more negative",
         "value": int((ds < 0).sum()), "note": "delta_sRGES < 0"},
        {"scope": "population", "quantity": "drugs scoring less negative",
         "value": int((ds > 0).sum()),
         "note": "delta_sRGES > 0; zero by construction, both changed cells "
                 "take a more negative estimate"},
        {"scope": "population", "quantity": "drugs with unchanged score",
         "value": int((ds == 0).sum()),
         "note": "no instance in either changed cell"},
        {"scope": "population", "quantity": "median delta_sRGES",
         "value": median_shift, "note": ""},
        {"scope": "population", "quantity": "drugs rising in rank",
         "value": int((dr < 0).sum()), "note": ""},
        {"scope": "population", "quantity": "drugs falling in rank",
         "value": int((dr > 0).sum()), "note": ""},
        {"scope": "population", "quantity": "drugs unchanged in rank",
         "value": int((dr == 0).sum()), "note": ""},
        {"scope": "population", "quantity": "median abs delta_rank",
         "value": float(dr.abs().median()),
         "note": "over all scored drugs, both directions"},
        {"scope": "population", "quantity": "mean abs delta_rank",
         "value": float(dr.abs().mean()), "note": ""},
        {"scope": "population", "quantity": "max abs delta_rank",
         "value": int(dr.abs().max()), "note": ""},
    ]

    for name, role in ([(n, "validated") for n in VALIDATED]
                       + [(n, "separate LINCS entry") for n in SEPARATE_ENTRY]):
        r = d.loc[d["pert_iname"] == name]
        if len(r) != 1:
            raise ValueError(f"{name}: expected one row, found {len(r)}")
        r = r.iloc[0]
        shift = float(r["delta_sRGES"])
        rows.append({
            "scope": name, "quantity": "delta_sRGES", "value": shift,
            "note": f"role: {role}; "
                    + ("steeper" if shift < median_shift else "shallower")
                    + " than the median shift; "
                    f"rank {int(r['rank_binchen_r'])} -> "
                    f"{int(r['rank_corrected'])}",
        })

    out = pd.DataFrame(rows)
    path = OOUT_DIR / "correction_direction_audit.tsv"
    out.to_csv(path, sep="\t", index=False)
    print(out.to_string(index=False))
    print(f"\nwritten: {path}")


if __name__ == "__main__":
    main()
