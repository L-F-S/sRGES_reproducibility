#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Locates the four compounds Chen et al. (2017) validated experimentally in LIHC
in the LIHC drug ranking scored under the published dose/time offset mapping
and under the semantically corrected one.

Design
------
Per-instance RGES is read from the authors' own all_lincs_score.csv, so the
per-signature scoring is identical on both sides and only the summarisation
differs. The summarisation driver is the one of sRGES_all_cmpds.R, which wrote
the bundle's per-drug file:

    cell-line `cor` weighting on, with the per-cancer `cor` table; instances
    from cell lines absent from that table are dropped;
    the dose/time window (dose > 0, time in {6, 24}) applied to the correction
    model only (restrict_to_valid_dose_time=False);
    the correction model built before the cell-line join.

Two arms differ only in the mapping from the four (dose_bin, time_bin) cells to
the four bucket means of the correction model:

    binchen_r   the integer-indexed mapping of getsRGES, which reproduces the
                published values
    corrected   the semantically matched mapping

Validity gate: the binchen_r arm is first compared with the bundle file
lincs_cancer_sRGES.csv. If the largest per-drug |difference| exceeds
REPRODUCTION_TOLERANCE, or any drug's instance count differs, or the join is
incomplete, the script stops before scoring the corrected arm.

The four compounds are named in the Results section of the article
("Experimental validation of drug hits for LIHC"); their pert_iname strings in
the LINCS tables are listed in VALIDATED below. `pyrvinium` is scored alongside
`pyrvinium-pamoate` because the LINCS library carries both names as separate
entries.

Inputs
------
BC_DISEASE_DATA/LIHC/all_lincs_score.csv        per-instance RGES
BC_DISEASE_DATA/LIHC/lincs_cancer_sRGES.csv     bundle per-drug sRGES
BC_DISEASE_DATA/LIHC/cell_line_LIHC_tacle.csv   per-cell-line cor
BC_DISEASE_DATA/raw/cell_line_lincs_ccle.csv    CCLE -> LINCS cell ids
DATA_DIR/BinChen2017/SD6.xlsx                   published per-drug table

Outputs
-------
OUT_DIR:
    validated_compounds_reproduction_check.tsv  the validity gate
    validated_compounds_under_correction.tsv    one row per compound
    validated_compounds_selection_context.tsv   entries ranked above each one
    srges_rank_overlap_binchen_r_vs_corrected.tsv  top-K membership overlap
    srges_lihc_binchen_r_vs_corrected.tsv       both scores for all drugs

Usage
-----
    python /home/signorini/binchen_review/src/validated_compounds_under_correction.py

Conventions
-----------
sRGES keeps the RGES sign convention: most negative = strongest reversal.
Rank 1 is the most negative sRGES; percentile is rank(pct=True) x 100 of the
score among all scored drugs, so a lower percentile is a stronger reversal.
"""
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

NETCOS_SRC = Path("/home/signorini/netcos/src")
if str(NETCOS_SRC) not in sys.path:
    sys.path.insert(0, str(NETCOS_SRC))

import conf  # noqa: E402
from sRGES import compute_sRGES  # noqa: E402
from loader import (  # noqa: E402
    load_binchen_all_lincs_score,
    load_reference_full_sRGES,
    cor_weights_for_disease,
)

DISEASE = "LIHC"
OUT_DIR = Path("/home/signorini/binchen_review/other_outputs")

# Largest per-drug |difference| at which the binchen_r arm still counts as
# reproducing the bundle file. Both sides are means of double-precision sums,
# so the attainable agreement is float round-off.
REPRODUCTION_TOLERANCE = 1e-12

# pert_iname of the four compounds validated in vitro, plus the second LINCS
# entry carrying the pyrvinium name.
VALIDATED = [
    ("strophanthidin", "validated"),
    ("FCCP", "validated"),
    ("CGK-733", "validated"),
    ("pyrvinium-pamoate", "validated"),
    ("pyrvinium", "same compound, separate LINCS entry"),
]

TOP_K = (10, 50, 100)

SD6_PATH = conf.DATA_DIR / "BinChen2017" / "SD6.xlsx"
SD6_SHEET = "lincs_cancer_sRGES.csv"
SD6_HEADER_ROW = 2


def score(inp, weights, mode):
    """Per-drug sRGES under one offset mapping, with ranks and percentiles."""
    s = compute_sRGES(
        inp, score_col="RGES",
        cell_lines=None,
        cell_line_weights=weights,
        apply_cor_weight=True,
        filter_is_gold=False,
        srges_diff_mode=mode,
        restrict_to_valid_dose_time=False,
    )
    s = s.sort_values("sRGES").reset_index(drop=True)
    s["rank"] = s["sRGES"].rank(method="min").astype(int)
    s["percentile"] = s["sRGES"].rank(pct=True) * 100
    return s


def reproduction_check(mine, ref):
    m = mine.merge(ref, on="pert_iname", suffixes=("_mine", "_ref"))
    d = (m["sRGES_mine"] - m["sRGES_ref"]).abs()
    row = {
        "disease": DISEASE,
        "arm": "binchen_r",
        "target": "lincs_cancer_sRGES.csv (data bundle)",
        "n_drugs_target": int(len(ref)),
        "n_drugs_joined": int(len(m)),
        "n_instances_mine": int(mine["n"].sum()),
        "n_instances_reference": int(ref["n"].sum()),
        "n_drugs_instance_count_differs": int((m["n_mine"] != m["n_ref"]).sum()),
        "max_abs_diff": float(d.max()),
        "mean_abs_diff": float(d.mean()),
        "tolerance": REPRODUCTION_TOLERANCE,
    }
    row["reproduced"] = bool(
        row["max_abs_diff"] <= REPRODUCTION_TOLERANCE
        and row["n_drugs_instance_count_differs"] == 0
        and row["n_drugs_joined"] == row["n_drugs_target"]
    )
    return row


def load_sd6():
    sd6 = pd.read_excel(SD6_PATH, sheet_name=SD6_SHEET, header=SD6_HEADER_ROW)
    return sd6.rename(columns={sd6.columns[0]: "row_index"})


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    inp = load_binchen_all_lincs_score(DISEASE)
    ref = load_reference_full_sRGES(DISEASE)
    weights = cor_weights_for_disease(DISEASE)
    if weights is None:
        raise FileNotFoundError(
            f"No per-cell-line cor table for {DISEASE}; the bundle file is "
            f"cor-weighted and cannot be reproduced without it."
        )

    published = score(inp, weights, "binchen_r")

    check = reproduction_check(published, ref)
    pd.DataFrame([check]).to_csv(
        OUT_DIR / "validated_compounds_reproduction_check.tsv",
        sep="\t", index=False,
    )
    print("--- validity gate: binchen_r vs the data bundle ---")
    for k, v in check.items():
        print(f"  {k:34s} {v}")
    if not check["reproduced"]:
        raise AssertionError(
            f"The binchen_r arm no longer reproduces lincs_cancer_sRGES.csv "
            f"(max |difference| {check['max_abs_diff']:.3e}, tolerance "
            f"{REPRODUCTION_TOLERANCE:.0e}, "
            f"{check['n_drugs_instance_count_differs']} drugs with a "
            f"different instance count, {check['n_drugs_joined']} of "
            f"{check['n_drugs_target']} joined). Nothing downstream is "
            f"reported."
        )

    corrected = score(inp, weights, "corrected")
    n_drugs = len(published)
    if len(corrected) != n_drugs:
        raise AssertionError(
            f"The two arms scored different drug sets: {n_drugs} vs "
            f"{len(corrected)}."
        )

    both = published.merge(
        corrected, on="pert_iname", suffixes=("_binchen_r", "_corrected")
    )
    both["delta_sRGES"] = both["sRGES_corrected"] - both["sRGES_binchen_r"]
    both["delta_rank"] = both["rank_corrected"] - both["rank_binchen_r"]
    both["delta_percentile"] = (both["percentile_corrected"]
                                - both["percentile_binchen_r"])
    both = both.sort_values("sRGES_binchen_r")
    both.to_csv(OUT_DIR / "srges_lihc_binchen_r_vs_corrected.tsv",
                sep="\t", index=False)

    # The four validated compounds.
    sd6 = load_sd6().set_index("pert_iname")["sRGES"]
    rows = []
    for name, role in VALIDATED:
        hit = both[both["pert_iname"] == name]
        if len(hit) != 1:
            raise KeyError(
                f"{name}: expected exactly one row in the LIHC ranking, "
                f"found {len(hit)}."
            )
        r = hit.iloc[0]
        rows.append({
            "pert_iname": name,
            "role": role,
            "n_instances": int(r["n_binchen_r"]),
            "n_drugs_scored": n_drugs,
            "sRGES_SD6_published_table": (float(sd6[name])
                                          if name in sd6.index else float("nan")),
            "sRGES_binchen_r": float(r["sRGES_binchen_r"]),
            "rank_binchen_r": int(r["rank_binchen_r"]),
            "percentile_binchen_r": float(r["percentile_binchen_r"]),
            "sRGES_corrected": float(r["sRGES_corrected"]),
            "rank_corrected": int(r["rank_corrected"]),
            "percentile_corrected": float(r["percentile_corrected"]),
            "delta_sRGES": float(r["delta_sRGES"]),
            "delta_rank": int(r["delta_rank"]),
            "delta_percentile": float(r["delta_percentile"]),
        })
    table = pd.DataFrame(rows)
    table.to_csv(OUT_DIR / "validated_compounds_under_correction.tsv",
                 sep="\t", index=False)
    print("\n--- the validated compounds under both mappings ---")
    print(table.to_string(index=False))

    # What the sRGES rank alone would have selected. The article's four hits
    # are "the top four compounds that have not been previously studied in
    # LIHC", so a filter beyond the rank was applied; the counts below say how
    # many better-scoring entries that filter had to pass over, split by
    # whether the LINCS library gives the entry a compound name at all.
    both["unnamed_brd_code"] = both["pert_iname"].str.startswith("BRD-")
    ctx = []
    for name, role in VALIDATED:
        for arm in ("binchen_r", "corrected"):
            r = both.loc[both["pert_iname"] == name, f"rank_{arm}"].iloc[0]
            above = both[both[f"rank_{arm}"] < r]
            ctx.append({
                "pert_iname": name,
                "role": role,
                "arm": arm,
                "rank": int(r),
                "n_drugs_ranked_above": int(len(above)),
                "n_above_unnamed_brd_code": int(above["unnamed_brd_code"].sum()),
                "n_above_named_compound": int((~above["unnamed_brd_code"]).sum()),
            })
    ctx_df = pd.DataFrame(ctx)
    ctx_df["n_drugs_scored"] = n_drugs
    ctx_df["n_unnamed_brd_codes_scored"] = int(both["unnamed_brd_code"].sum())
    ctx_df.to_csv(OUT_DIR / "validated_compounds_selection_context.tsv",
                  sep="\t", index=False)
    print("\n--- entries ranked above each validated compound ---")
    print(ctx_df.to_string(index=False))

    # Reordering of the ranking as a whole.
    ov = []
    for k in TOP_K:
        a = set(both.nsmallest(k, "sRGES_binchen_r")["pert_iname"])
        b = set(both.nsmallest(k, "sRGES_corrected")["pert_iname"])
        ov.append({
            "disease": DISEASE,
            "k": k,
            "n_shared": len(a & b),
            "overlap_fraction": len(a & b) / k,
            "n_drugs_scored": n_drugs,
        })
    ov_df = pd.DataFrame(ov)
    ov_df["spearman_rho_all_drugs"] = float(
        stats.spearmanr(both["sRGES_binchen_r"], both["sRGES_corrected"])[0]
    )
    ov_df["pearson_r_all_drugs"] = float(
        stats.pearsonr(both["sRGES_binchen_r"], both["sRGES_corrected"])[0]
    )
    ov_df["max_abs_delta_sRGES_all_drugs"] = float(both["delta_sRGES"].abs().max())
    ov_df["mean_abs_delta_sRGES_all_drugs"] = float(both["delta_sRGES"].abs().mean())
    ov_df["max_abs_delta_rank_all_drugs"] = int(both["delta_rank"].abs().max())
    ov_df.to_csv(OUT_DIR / "srges_rank_overlap_binchen_r_vs_corrected.tsv",
                 sep="\t", index=False)
    print("\n--- LIHC ranking: binchen_r vs corrected ---")
    print(ov_df.to_string(index=False))
    print(f"\nwritten to {OUT_DIR}")


if __name__ == "__main__":
    main()
