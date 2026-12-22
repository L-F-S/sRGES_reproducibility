"""Test whether the `standard_value_median` column of Chen 2017 Supplementary Data 8
can be reproduced by the median recipes used in the accompanying R code.

Design
------
Four recipes are applied to two row sources, for each of the three cancers
(BRCA, LIHC, COAD), and each resulting per-drug median is compared with the
`standard_value_median` value carried by the rows of SD8.

Recipes, each transcribed from the published R code:

  A  cancer_lines_IC50   subset(standard_type == "IC50" & cell_line %in% cell_lines$ChEMBL),
                         unique() over the seven identifying columns, then
                         aggregate(standard_value ~ pert_iname, median)
  B  all_rows            no subset; unique() over the same seven columns; median
  C  single_line_IC50    subset(standard_type == "IC50" & cell_line == the cancer's
                         showcase line: MCF7 (BRCA), HepG2 (LIHC), HT-29 (COAD));
                         unique(); median
  D  naive               median of standard_value per pert_iname, no subset and no
                         de-duplication

The seven columns of the unique() step are pert_iname, doc_id, standard_value,
standard_type, description, organism and cell_line.

Row sources:

  sd8        the BRCA / LIHC / COAD sheets of SD8.xlsx
  confirmed  the per-cancer lincs_drug_activity_confirmed.csv tables shipped with
             the paper's data archive, which are what the R code reads

A drug counts as matching when the recomputed median and the value in SD8 agree to
within a relative tolerance; both a strict and a loose tolerance are reported, the
loose one to absorb the rounding visible in the spreadsheet.

Inputs
------
SD8.xlsx, the per-cancer lincs_drug_activity_confirmed.csv tables, and the
per-cancer cell-line tables raw/cell_lines/<cancer>_cell_lines.csv, whose ChEMBL
column defines the cell-line set of recipe A. Paths are set below.

Outputs
-------
other_outputs/sd8_median_recipes_summary.tsv   one row per cancer x source x recipe:
                                               drugs compared, mismatches, mismatch rate
other_outputs/sd8_median_recipes_per_drug.tsv  one row per cancer x source x recipe x drug:
                                               the SD8 value, the recomputed value, the
                                               relative difference and the match flags

Usage
-----
Run with an interpreter that has pandas and openpyxl:

    python src/sd8_median_recipes.py

Conventions
-----------
IC50 values are in nM, as published. Medians are computed on the published
`standard_value` column without unit conversion, since the recipes under test do
the same.
"""

from pathlib import Path

import numpy as np
import pandas as pd

# --- paths and parameters ---------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"

DATA_DIR = Path("/home/signorini/data/BinChen2017")
SD8_FILE = DATA_DIR / "SD8.xlsx"
CHEN_DATA_DIR = DATA_DIR / "data" / "data"

CANCERS = ["BRCA", "LIHC", "COAD"]

# The single cell line each cancer is showcased on, named as ChEMBL names it.
SHOWCASE_LINE = {"BRCA": "MCF7", "LIHC": "HepG2", "COAD": "HT-29"}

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

MEDIAN_COL = "standard_value_median"
RTOL_STRICT = 1e-6
RTOL_LOOSE = 1e-3

# --- helpers ----------------------------------------------------------------


def read_cr_csv(path):
    """Read a CSV whose lines are separated by carriage returns."""
    text = path.read_bytes().decode("utf-8", errors="replace")
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    from io import StringIO

    return pd.read_csv(StringIO(text), low_memory=False)


def chembl_lines(cancer):
    """The ChEMBL cell-line names listed for one cancer."""
    table = read_cr_csv(CHEN_DATA_DIR / "raw" / "cell_lines" / f"{cancer}_cell_lines.csv")
    names = table["ChEMBL"].dropna().astype(str).str.strip()
    return set(n for n in names if n)


def deduplicate(rows):
    """The unique() step of the R code, over the seven identifying columns."""
    present = [c for c in UNIQUE_COLS if c in rows.columns]
    return rows.drop_duplicates(subset=present)


def median_per_drug(rows):
    """aggregate(standard_value ~ pert_iname, median), dropping missing values."""
    clean = rows.dropna(subset=["pert_iname", "standard_value"])
    if clean.empty:
        return pd.Series(dtype=float)
    return clean.groupby("pert_iname")["standard_value"].median()


# --- the four recipes -------------------------------------------------------


def recipe_cancer_lines_ic50(rows, cancer):
    lines = chembl_lines(cancer)
    subset = rows[(rows["standard_type"] == "IC50") & (rows["cell_line"].isin(lines))]
    return median_per_drug(deduplicate(subset))


def recipe_all_rows(rows, cancer):
    return median_per_drug(deduplicate(rows))


def recipe_single_line_ic50(rows, cancer):
    line = SHOWCASE_LINE[cancer]
    subset = rows[(rows["standard_type"] == "IC50") & (rows["cell_line"] == line)]
    return median_per_drug(deduplicate(subset))


def recipe_naive(rows, cancer):
    return median_per_drug(rows)


RECIPES = {
    "A_cancer_lines_IC50": recipe_cancer_lines_ic50,
    "B_all_rows": recipe_all_rows,
    "C_single_line_IC50": recipe_single_line_ic50,
    "D_naive": recipe_naive,
}


# --- the published values ---------------------------------------------------


def published_medians(sd8_rows):
    """The `standard_value_median` carried by SD8, one value per drug.

    Reports how many drugs carry more than one distinct value, since the column is
    only well defined per drug if it carries exactly one.
    """
    rows = sd8_rows.dropna(subset=["pert_iname", MEDIAN_COL])
    grouped = rows.groupby("pert_iname")[MEDIAN_COL]
    n_distinct = grouped.nunique()
    inconsistent = sorted(n_distinct[n_distinct > 1].index)
    return grouped.first(), inconsistent


# --- comparison -------------------------------------------------------------


def compare(published, recomputed):
    """Join the published and recomputed medians and flag the mismatches."""
    joined = pd.DataFrame({"sd8_median": published}).join(
        pd.DataFrame({"recomputed_median": recomputed}), how="inner"
    )
    if joined.empty:
        joined["rel_diff"] = []
        joined["match_strict"] = []
        joined["match_loose"] = []
        return joined
    scale = joined["sd8_median"].abs().where(lambda s: s > 0, other=1.0)
    joined["rel_diff"] = (joined["recomputed_median"] - joined["sd8_median"]).abs() / scale
    joined["match_strict"] = joined["rel_diff"] <= RTOL_STRICT
    joined["match_loose"] = joined["rel_diff"] <= RTOL_LOOSE
    return joined


def main():
    OOUT_DIR.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    per_drug_frames = []

    for cancer in CANCERS:
        sd8_rows = pd.read_excel(SD8_FILE, sheet_name=cancer)
        confirmed_rows = read_cr_csv(CHEN_DATA_DIR / cancer / "lincs_drug_activity_confirmed.csv")

        published, inconsistent = published_medians(sd8_rows)

        sources = {"sd8": sd8_rows, "confirmed": confirmed_rows}

        for source_name, rows in sources.items():
            for recipe_name, recipe in RECIPES.items():
                recomputed = recipe(rows, cancer)
                joined = compare(published, recomputed)

                n = len(joined)
                n_mis_strict = int((~joined["match_strict"]).sum()) if n else 0
                n_mis_loose = int((~joined["match_loose"]).sum()) if n else 0

                summary_rows.append(
                    {
                        "cancer": cancer,
                        "source": source_name,
                        "recipe": recipe_name,
                        "n_rows_source": len(rows),
                        "n_drugs_sd8": int(published.shape[0]),
                        "n_drugs_recomputed": int(recomputed.shape[0]),
                        "n_drugs_compared": n,
                        "n_mismatch_strict": n_mis_strict,
                        "mismatch_rate_strict": (n_mis_strict / n) if n else np.nan,
                        "n_mismatch_loose": n_mis_loose,
                        "mismatch_rate_loose": (n_mis_loose / n) if n else np.nan,
                        "n_drugs_multiple_sd8_medians": len(inconsistent),
                    }
                )

                if n:
                    frame = joined.reset_index().rename(columns={"index": "pert_iname"})
                    frame.insert(0, "recipe", recipe_name)
                    frame.insert(0, "source", source_name)
                    frame.insert(0, "cancer", cancer)
                    per_drug_frames.append(frame)

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OOUT_DIR / "sd8_median_recipes_summary.tsv", sep="\t", index=False)

    if per_drug_frames:
        per_drug = pd.concat(per_drug_frames, ignore_index=True)
        per_drug.to_csv(OOUT_DIR / "sd8_median_recipes_per_drug.tsv", sep="\t", index=False)

    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(
            summary[
                [
                    "cancer",
                    "source",
                    "recipe",
                    "n_drugs_compared",
                    "n_mismatch_strict",
                    "mismatch_rate_strict",
                    "n_mismatch_loose",
                    "mismatch_rate_loose",
                ]
            ].to_string(index=False)
        )

    best = summary.dropna(subset=["mismatch_rate_loose"])
    if not best.empty:
        row = best.loc[best["mismatch_rate_loose"].idxmin()]
        print(
            f"\nClosest recipe overall: {row['recipe']} on {row['source']} rows "
            f"({row['cancer']}), {row['n_mismatch_loose']}/{row['n_drugs_compared']} "
            f"drugs mismatching at rtol {RTOL_LOOSE}."
        )


if __name__ == "__main__":
    main()
