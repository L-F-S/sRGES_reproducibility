# The SD8 `standard_value_median` column against the recipes in the published code

Script: `src/sd8_median_recipes.py`. Tables: `sd8_median_recipes_summary.tsv`, `sd8_median_recipes_per_drug.tsv`. Run 18/12/2026.

## What was tested

Four median recipes, each transcribed from the published R code, applied per cancer to two row sources and compared with the `standard_value_median` value that SD8 carries for each drug.

| recipe | rows it aggregates | transcribed from |
|---|---|---|
| A `cancer_lines_IC50` | `standard_type == "IC50"` and `cell_line` in the cancer's ChEMBL line list, de-duplicated | `sRGES_IC50.R:56–58` (the recipe behind Fig. 3 / sRGES) |
| B `all_rows` | every row, de-duplicated | `compute_reversed_genes.R:59–61` |
| C `single_line_IC50` | `standard_type == "IC50"` on the cancer's showcase line (MCF7, HepG2, HT-29), de-duplicated | `RGES_IC50_in_single_cell_lines.R:109–110` |
| D `naive` | every row, no de-duplication | the plain reading of the column name |

Row sources: the SD8 sheets themselves, and the `lincs_drug_activity_confirmed.csv` tables shipped with the paper's data archive, which are what the R code reads. De-duplication follows the `unique()` step over `pert_iname`, `doc_id`, `standard_value`, `standard_type`, `description`, `organism` and `cell_line`.

## Result

**No recipe reproduces the column.** Mismatch counts are identical from either row source, so this is not an artifact of the spreadsheet:

| cancer | A (Fig. 3 recipe) | B all rows | C single line | D naive |
|---|---|---|---|---|
| BRCA | 12/119 (10.1 %) | **12/124 (9.7 %)** | 41/115 (35.7 %) | **12/124 (9.7 %)** |
| LIHC | 22/58 (37.9 %) | **5/59 (8.5 %)** | 11/47 (23.4 %) | **5/59 (8.5 %)** |
| COAD | 9/98 (9.2 %) | **9/100 (9.0 %)** | 37/78 (47.4 %) | **9/100 (9.0 %)** |

The closest is a plain median over all rows of the cancer, mismatching 8.5–9.7 % of drugs. De-duplication is almost inert: B and D give identical mismatch counts and identical match flags, and differ in value for one drug of 283 (BRCA tamoxifen, 904 nM against 952 nM). The recipe the paper's own Fig. 3 / sRGES analysis uses (A) does worse, and on LIHC much worse. Restricting to the showcase cell line (C) is worst on two of three cancers.

Strict (relative 1e-6) and loose (1e-3) tolerances give the same counts throughout, so the mismatches are not rounding. They are large: on recipe B, emodin (LIHC) is 13 100 against 34 100 recomputed, BRD-K63784565 981 against 2 340, amonafide (BRCA) 1 740 against 3 740, vinblastine (LIHC) 220.13 against 0.26.

The column is internally consistent — no drug carries more than one distinct `standard_value_median` in any of the three sheets — so the mismatch is between the column and the rows beside it, not within the column.

## What this settles

The qualitative claim holds and is now measured: the published column cannot be reconstructed from the data published with it, under any aggregation the authors' own code performs. Since the string `standard_value_median` appears nowhere in the repository and every script recomputes its own median, the defect is confined to the data record and does not propagate to the published figures.

It also resolves two older discrepancies. The counts in `logs/SD8*_IC50_different_medians.xlsx` — BRCA 41, LIHC 11 — are recipe C, not a failure to reconcile; and the earlier "8–14 %" range came from quoting the all-rows and IC50-only variants together rather than from a single recipe.
