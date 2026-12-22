"""Test the Supplementary Data 8 `standard_value_median` column against aggregations
that do not occur in the published R code.

Design
------
`sd8_median_recipes.py` tests the four median recipes the authors' own code performs.
This script widens the search to aggregations the code never performs, so that the
statement "no aggregation of the published rows reproduces the column" is measured
rather than assumed. Every alternative is applied per cancer to the Supplementary
Data 8 rows and compared per drug with the column, pooling the three cancers.

Three families are tested:

  statistic     mean, geometric mean, minimum, maximum, and the two non-interpolating
                medians (the lower and the higher of the two central order statistics)
                in place of the interpolating median
  row set       IC50 rows only with no cell-line filter; non-IC50 rows only; the three
                cancer sheets pooled before aggregation
  key           de-duplication on pairs of columns rather than the seven of the R code,
                and grouping on pref_name, pubchem_cid, standard_inchi or pert_id in
                place of pert_iname

Two properties of the column itself are also reported: how many drugs appearing in
more than one sheet carry the same value in two of them, and how many mismatching
values are the arithmetic mean of two of the drug's own published values, which is
the signature of a median taken over an even-sized set wider than the published one.

Inputs
------
SD8.xlsx. The path is set below.

Outputs
-------
other_outputs/sd8_median_alternatives.tsv        one row per alternative: drugs
                                                 compared, mismatches, mismatch rate
other_outputs/sd8_median_alternatives_notes.tsv  the two column properties, one row
                                                 each, as name and value

Usage
-----
Run with an interpreter that has pandas and openpyxl:

    python src/sd8_median_alternatives.py

Conventions
-----------
IC50 values are in nM, as published. A drug counts as matching when the recomputed
value and the column agree to within a relative tolerance of 1e-6, the tolerance at
which `sd8_median_recipes.py` reports.
"""

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

# --- paths and parameters ---------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"

SD8_FILE = Path("/home/signorini/data/BinChen2017/SD8.xlsx")
CANCERS = ["BRCA", "LIHC", "COAD"]

MEDIAN_COL = "standard_value_median"
RTOL = 1e-6

# The columns of the unique() step in the R code.
UNIQUE_COLS = [
    "pert_iname",
    "doc_id",
    "standard_value",
    "standard_type",
    "description",
    "organism",
    "cell_line",
]

# --- helpers ----------------------------------------------------------------


def published_medians(rows):
    """The `standard_value_median` carried by the sheet, one value per drug."""
    clean = rows.dropna(subset=["pert_iname", MEDIAN_COL])
    return clean.groupby("pert_iname")[MEDIAN_COL].first()


def mismatches(published, recomputed):
    """Drugs compared and drugs disagreeing beyond the relative tolerance."""
    joined = pd.DataFrame({"pub": published}).join(
        pd.DataFrame({"rec": recomputed}), how="inner"
    )
    if joined.empty:
        return 0, 0
    scale = joined["pub"].abs().where(lambda s: s > 0, other=1.0)
    rel = (joined["rec"] - joined["pub"]).abs() / scale
    return len(joined), int((rel > RTOL).sum())


def aggregate(rows, key="pert_iname", stat="median", dedup=UNIQUE_COLS):
    """Group `standard_value` by `key` and reduce it with `stat`."""
    if dedup is not None:
        present = [c for c in dedup if c in rows.columns]
        rows = rows.drop_duplicates(subset=present)
    clean = rows.dropna(subset=[key, "standard_value"])
    if clean.empty:
        return pd.Series(dtype=float)
    grouped = clean.groupby(key)["standard_value"]
    if stat == "median":
        return grouped.median()
    if stat == "mean":
        return grouped.mean()
    if stat == "geomean":
        return grouped.apply(lambda s: float(np.exp(np.log(s[s > 0]).mean())) if (s > 0).any() else np.nan)
    if stat == "min":
        return grouped.min()
    if stat == "max":
        return grouped.max()
    if stat == "median_low":
        return grouped.apply(lambda s: float(np.sort(s.values)[(len(s) - 1) // 2]))
    if stat == "median_high":
        return grouped.apply(lambda s: float(np.sort(s.values)[len(s) // 2]))
    raise ValueError(stat)


# --- the alternatives -------------------------------------------------------
# Each entry maps a label to a function of (sheet rows) returning a per-drug series
# indexed by pert_iname, or by another key when the key itself is what varies.

ALTERNATIVES = {
    "median, all rows (recipe B/D, reference)": lambda r: aggregate(r),
    "median, IC50 rows only, no cell-line filter": lambda r: aggregate(
        r[r["standard_type"] == "IC50"]
    ),
    "median, non-IC50 rows only": lambda r: aggregate(r[r["standard_type"] != "IC50"]),
    "median, dedup on pert_iname + standard_value": lambda r: aggregate(
        r, dedup=["pert_iname", "standard_value"]
    ),
    "median, dedup on pert_iname + doc_id": lambda r: aggregate(
        r, dedup=["pert_iname", "doc_id"]
    ),
    "median, no dedup, lower central value": lambda r: aggregate(
        r, stat="median_low", dedup=None
    ),
    "median, no dedup, higher central value": lambda r: aggregate(
        r, stat="median_high", dedup=None
    ),
    "mean, deduplicated": lambda r: aggregate(r, stat="mean"),
    "mean, no dedup": lambda r: aggregate(r, stat="mean", dedup=None),
    "geometric mean, deduplicated": lambda r: aggregate(r, stat="geomean"),
    "minimum": lambda r: aggregate(r, stat="min"),
    "maximum": lambda r: aggregate(r, stat="max"),
}

# Alternative grouping keys, mapped back to pert_iname for the comparison.
ALTERNATIVE_KEYS = ["pref_name", "pubchem_cid", "standard_inchi", "pert_id"]


def by_alternative_key(rows, key):
    """Median grouped on `key`, then carried back to each drug of that group."""
    if key not in rows.columns:
        return pd.Series(dtype=float)
    clean = rows.dropna(subset=[key, "pert_iname", "standard_value"])
    present = [c for c in UNIQUE_COLS if c in clean.columns]
    deduped = clean.drop_duplicates(subset=present)
    per_key = deduped.groupby(key)["standard_value"].median()
    link = clean.drop_duplicates(subset=["pert_iname"]).set_index("pert_iname")[key]
    return link.map(per_key).dropna()


def main():
    OOUT_DIR.mkdir(parents=True, exist_ok=True)

    sheets = {c: pd.read_excel(SD8_FILE, sheet_name=c) for c in CANCERS}
    published = {c: published_medians(s) for c, s in sheets.items()}

    results = []

    for label, func in ALTERNATIVES.items():
        compared = mismatch = 0
        for cancer in CANCERS:
            n, m = mismatches(published[cancer], func(sheets[cancer]))
            compared += n
            mismatch += m
        results.append((label, compared, mismatch))

    for key in ALTERNATIVE_KEYS:
        compared = mismatch = 0
        for cancer in CANCERS:
            n, m = mismatches(published[cancer], by_alternative_key(sheets[cancer], key))
            compared += n
            mismatch += m
        results.append((f"median, grouped on {key}", compared, mismatch))

    # The three sheets pooled before aggregation, compared against each sheet's column.
    pooled = aggregate(pd.concat(sheets.values(), ignore_index=True))
    compared = mismatch = 0
    for cancer in CANCERS:
        n, m = mismatches(published[cancer], pooled)
        compared += n
        mismatch += m
    results.append(("median over the three sheets pooled", compared, mismatch))

    table = pd.DataFrame(results, columns=["alternative", "n_drugs_compared", "n_mismatch"])
    table["mismatch_rate"] = table["n_mismatch"] / table["n_drugs_compared"]
    table = table.sort_values("mismatch_rate").reset_index(drop=True)
    table.to_csv(OOUT_DIR / "sd8_median_alternatives.tsv", sep="\t", index=False)

    # --- two properties of the column itself ---------------------------------

    wide = pd.DataFrame(published)
    multi = wide[wide.notna().sum(axis=1) > 1]
    shared = [
        name
        for name, row in multi.iterrows()
        if len(set(row.dropna().values)) < len(row.dropna())
    ]

    # How many mismatching published values are the mean of two published rows.
    pair_mean = 0
    total_mismatch = 0
    for cancer in CANCERS:
        rec = aggregate(sheets[cancer])
        joined = pd.DataFrame({"pub": published[cancer]}).join(
            pd.DataFrame({"rec": rec}), how="inner"
        )
        scale = joined["pub"].abs().where(lambda s: s > 0, other=1.0)
        bad = joined[((joined["rec"] - joined["pub"]).abs() / scale) > RTOL]
        total_mismatch += len(bad)
        for drug, row in bad.iterrows():
            values = sheets[cancer].loc[
                sheets[cancer]["pert_iname"] == drug, "standard_value"
            ].dropna().unique()
            if any(
                abs((a + b) / 2 - row["pub"]) <= RTOL * max(abs(row["pub"]), 1.0)
                for a, b in combinations(values, 2)
            ):
                pair_mean += 1

    notes = pd.DataFrame(
        [
            ("drugs appearing in more than one sheet", len(multi)),
            ("of those, sharing a value in two sheets", len(shared)),
            ("names of those drugs", ", ".join(sorted(shared))),
            ("recipe-B mismatches, three cancers pooled", total_mismatch),
            ("of those, the mean of two published rows", pair_mean),
        ],
        columns=["property", "value"],
    )
    notes.to_csv(OOUT_DIR / "sd8_median_alternatives_notes.tsv", sep="\t", index=False)

    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(table.to_string(index=False))
        print()
        print(notes.to_string(index=False))


if __name__ == "__main__":
    main()
