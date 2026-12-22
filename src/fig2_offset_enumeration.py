"""Enumerate every assignment of dose/time offsets to the four (dose, time)
cells of the sRGES correction and plot how far each one lands from the
published per-drug table.

Design
------
The driver is held at the configuration of `sRGES_all_cmpds.R`: per-instance
RGES read from the authors' `all_lincs_score.csv`, instances restricted to the
cell lines carrying a `cor` value by the inner join on the per-cancer cell-line
table, every instance entering the per-drug mean, and each instance weighted by
`cor / max(cor)`. Only the offset mapping varies.

The correction model yields four bucket means, keyed "high 24", "high 6",
"low 24" and "low 6". Each of the four (dose bin, time bin) cells of the
summarisation is then assigned, independently of the others, one of those four
means or no offset at all: 5**4 = 625 assignments per cancer. Every assignment
is scored against the per-drug file of the data archive by the largest absolute
per-drug difference, and an assignment counts as reproducing the file when that
difference is at or below the tolerance set below.

Inputs
------
Through `conf` and `loader` of the NetCoS source tree (path set below):
  <BC_DISEASE_DATA>/<disease>/all_lincs_score.csv          per-instance RGES
  <BC_DISEASE_DATA>/<disease>/lincs_cancer_sRGES.csv       per-drug target
  <BC_DISEASE_DATA>/<disease>/cell_line_<disease>_tacle.csv per-cell-line cor
  <BC_DISEASE_DATA>/raw/cell_line_lincs_ccle.csv           CCLE -> LINCS ids

Outputs
-------
other_outputs/srges_offset_enumeration.tsv  one row per (disease, driver, assignment):
                                            the bucket given to each cell and
                                            the largest absolute per-drug
                                            difference from the archive file
imgs/fig2_offset_enumeration.png            one panel per cancer, the 625
imgs/fig2_offset_enumeration.pdf            assignments ordered by that
                                            difference on a log scale, the
                                            reproducing assignment marked

Usage
-----
    cd /home/signorini/binchen_review/src && \
        PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 \
        /home/signorini/miniforge3/envs/drug_repurposing/bin/python \
        fig2_offset_enumeration.py

Conventions
-----------
sRGES keeps the RGES sign convention: most negative = strongest reversal.
Dose bin "low" is pert_dose < 10 microM, time bin "short" is pert_time < 24 h,
matching `getsRGES`. All differences are dimensionless sRGES units.
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

NETCOS_SRC = Path("/home/signorini/netcos/src")
HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
OOUT_DIR = PROJECT / "other_outputs"
IMG_DIR = PROJECT / "imgs"

sys.path.insert(0, str(NETCOS_SRC))

import lfs_style  # noqa: E402
from loader import (  # noqa: E402
    load_binchen_all_lincs_score,
    load_reference_full_sRGES,
    cor_weights_for_disease,
)
from sRGES import build_reference_diff  # noqa: E402

DISEASES = ["LIHC", "BRCA", "COAD"]
CELLS = [("low", "short"), ("low", "long"), ("high", "short"), ("high", "long")]
BUCKETS = ["high 24", "high 6", "low 24", "low 6", "no offset"]
TOLERANCE = 1e-12

# Palette: the house before/after pair, used as accent on a neutral field.
BLUE = lfs_style.BEFORE
RED = lfs_style.AFTER
GREY = "#5a5a5a"


def enumerate_disease(disease):
    """Largest absolute per-drug difference from the archive file, per
    (driver configuration, offset assignment).

    Besides the offset assignment, the two binary driver settings that the
    attribution table isolates are varied: whether instances are weighted by
    `cor / max(cor)`, and whether the per-drug mean runs over every instance
    or only over the dose > 0 / time in {6, 24} h window used to fit the
    correction model. Four drivers x 625 assignments = 2500 combinations per
    cancer.
    """
    inp = load_binchen_all_lincs_score(disease)
    ref = load_reference_full_sRGES(disease)
    weights = cor_weights_for_disease(disease)
    diff = build_reference_diff(inp, score_col="RGES").to_dict()
    target = ref.set_index("pert_iname")["sRGES"]

    joined = inp[inp["cell_id"].isin(weights)]
    in_window = ((joined["pert_dose"].to_numpy() > 0)
                 & np.isin(joined["pert_time"].to_numpy(), [6, 24]))

    rows = []
    for use_cor, restrict in itertools.product([True, False], [False, True]):
        pred = joined[in_window] if restrict else joined
        cor = pred["cell_id"].map(weights).to_numpy(dtype=float)
        factor = cor / cor.max() if use_cor else np.ones(len(pred))
        rges = pred["RGES"].to_numpy(dtype=float)
        bin_dose = np.where(pred["pert_dose"].to_numpy() < 10, "low", "high")
        bin_time = np.where(pred["pert_time"].to_numpy() < 24, "short", "long")
        masks = {c: (bin_dose == c[0]) & (bin_time == c[1]) for c in CELLS}

        # Grouped exactly as the reference enumeration does, so the
        # floating-point summation order — and with it the last digit of the
        # residual — matches.
        names = pd.Index(pred["pert_iname"].to_numpy())
        n_drugs = int(names.nunique())

        for combo in itertools.product(BUCKETS, repeat=len(CELLS)):
            adjusted = rges.copy()
            for cell, bucket in zip(CELLS, combo):
                if bucket != "no offset":
                    adjusted[masks[cell]] += diff[bucket]
            per_drug = pd.Series(adjusted * factor,
                                 index=names).groupby(level=0).mean()
            worst = float((per_drug - target.reindex(per_drug.index)).abs().max())
            rows.append({
                "disease": disease,
                "cor_weighting": use_cor,
                "aggregation_set": ("dose>0 & time in {6,24}" if restrict
                                    else "all instances"),
                "n_instances_aggregated": int(len(pred)),
                "n_drugs": n_drugs,
                **{f"{d}_{t}": b for (d, t), b in zip(CELLS, combo)},
                "max_abs_diff": worst,
            })
    return pd.DataFrame(rows), diff


def reproducing_driver(table):
    """Rows of the driver configuration of `sRGES_all_cmpds.R`."""
    return table[table["cor_weighting"]
                 & (table["aggregation_set"] == "all instances")]


def main():
    OOUT_DIR.mkdir(parents=True, exist_ok=True)
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    tables, diffs, scales = [], {}, {}
    for disease in DISEASES:
        tab, diff = enumerate_disease(disease)
        tables.append(tab)
        diffs[disease] = diff
        scales[disease] = float(
            load_reference_full_sRGES(disease)["sRGES"].abs().median())
        n_all = int((tab["max_abs_diff"] <= TOLERANCE).sum())
        drv = reproducing_driver(tab)
        print(f"[{disease}] {int((drv['max_abs_diff'] <= TOLERANCE).sum())} of "
              f"{len(drv)} assignments at the sRGES_all_cmpds.R driver, and "
              f"{n_all} of {len(tab)} over all four drivers, reproduce "
              f"lincs_cancer_sRGES.csv at {TOLERANCE:.0e}")
    table = pd.concat(tables, ignore_index=True)
    out_tsv = OOUT_DIR / "srges_offset_enumeration.tsv"
    table.to_csv(out_tsv, sep="\t", index=False)
    print(f"written: {out_tsv}")

    low_cells = [f"{d}_{t}" for d, t in CELLS if d == "low"]
    lfs_style.apply()
    fig, axes = plt.subplots(1, len(DISEASES), figsize=(11.0, 4.1), sharey=True)
    caption_bits = []
    for ax, disease in zip(np.atleast_1d(axes), DISEASES):
        sub = (reproducing_driver(table[table["disease"] == disease])
               .sort_values("max_abs_diff").reset_index(drop=True))
        y = sub["max_abs_diff"].to_numpy()
        x = np.arange(1, len(y) + 1)
        hit = (y <= TOLERANCE)
        n_hit = int(hit.sum())
        # Assignments that agree with the reproducing one on both low-dose
        # cells: the near-miss family, which differs only over the two
        # high-dose cells and the near-zero "high 24" estimate.
        won = sub.loc[hit, low_cells].iloc[0]
        same_low = (sub[low_cells] == won).all(axis=1).to_numpy() & ~hit
        rest = ~hit & ~same_low

        ax.scatter(x[rest], y[rest], s=11, color=GREY, alpha=0.55,
                   linewidths=0, zorder=2,
                   label=f"a low-dose cell differs ({int(rest.sum())})")
        ax.scatter(x[same_low], y[same_low], s=26, facecolor="none",
                   edgecolor=BLUE, linewidths=1.0, zorder=3,
                   label=f"both low-dose cells as in the winner "
                         f"({int(same_low.sum())})")
        ax.scatter(x[hit], y[hit], s=46, facecolor=RED, edgecolor="black",
                   linewidths=0.6, zorder=5,
                   label=f"reproduces the archive file ({n_hit})")
        ax.axhline(TOLERANCE, color="black", linestyle=":", linewidth=1.1,
                   zorder=4, label=f"tolerance {TOLERANCE:.0e}")
        ax.set_yscale("log")
        ax.set_xlabel(f"assignment, ordered ({len(y)} in total)")
        ax.set_title(disease)
        lfs_style.grid(ax)

        near = float(y[same_low].min())
        far = float(y[rest].min())
        scale = scales[disease]
        ax.annotate(f"nearest with the low-dose\ncells right: {near:.1e}\n"
                    f"({100 * near / scale:.2f}% of the median |sRGES|)",
                    xy=(float(x[same_low][0]), near),
                    xytext=(0.30, 0.44), textcoords="axes fraction",
                    fontsize=7.6, color=BLUE, ha="left", va="center",
                    arrowprops=dict(arrowstyle="->", color=BLUE, linewidth=0.8))
        ax.annotate(f"nearest with a low-dose\ncell wrong: {far:.1e}",
                    xy=(float(x[rest][0]), far),
                    xytext=(0.30, 0.62), textcoords="axes fraction",
                    fontsize=7.6, color=GREY, ha="left", va="center",
                    arrowprops=dict(arrowstyle="->", color=GREY, linewidth=0.8))

        caption_bits.append(
            f"{disease}: {n_hit} of {len(y)} at {y[hit].max():.3g}; "
            f"nearest same-low-dose {near:.3g} "
            f"({100 * near / scale:.2f}% of median |sRGES| {scale:.3g}); "
            f"nearest differing-low-dose {far:.3g} "
            f"({100 * far / scale:.1f}%)")
    np.atleast_1d(axes)[0].set_ylabel("largest absolute per-drug difference\n"
                                      "from the archive sRGES")
    np.atleast_1d(axes)[0].legend(loc="lower right", fontsize=7.4)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = IMG_DIR / f"fig2_offset_enumeration.{ext}"
        fig.savefig(out)
        print(f"written: {out}")

    # The caption text is derived here so no count in it is written by hand.
    hits = table[table["max_abs_diff"] <= TOLERANCE]
    cells_of_hit = hits.set_index("disease")[
        ["cor_weighting", "aggregation_set"] + [f"{d}_{t}" for d, t in CELLS]]
    print("\nreproducing combination, per disease (all four drivers searched):")
    print(cells_of_hit.to_string())
    print("\nsame combination in every cancer: "
          f"{bool(cells_of_hit.drop_duplicates().shape[0] == 1)}")
    print("\ncaption facts: " + "; ".join(caption_bits))
    print("\nbucket means (LIHC):", {k: round(v, 7) for k, v in diffs["LIHC"].items()})


if __name__ == "__main__":
    main()
