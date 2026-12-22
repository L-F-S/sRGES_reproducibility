"""How much of the per-instance tie noise survives aggregation into sRGES.

Design
------
`RGES_computation_cmpd_all.R` ranks each drug signature with
`rank(-1 * z, ties.method = "random")`, so the per-instance RGES depends on the
state of the random number generator. This script measures what that dependence
costs at the per-drug level, where the paper's conclusions are drawn.

For each cancer the per-instance RGES of every published signature is recomputed
three times on the authors' own landmark matrix and landmark disease signature:

  state A, state B   ties broken at random, from two independent generators
  deterministic      ties broken by first occurrence

The ranking, the K-S terms

    a = max_j ( j/s - V_j/r ),   b = max_j ( V_j/r - (j-1)/s )

and RGES = ks_up - ks_down with ks = a when a > b and -b otherwise, reproduce
`cmap_score_new`. As a known-answer check the deterministic state is compared
with the published `cmap_score` column, which it must match on every signature
whose disease genes carry no tied z-score.

Each per-instance table is then aggregated into per-drug sRGES by
`sRGES.compute_sRGES` under the configuration of `sRGES_all_cmpds.R` (cell-line
cor weighting on, `binchen_r` offset mapping, dose/time window applied to the
correction model only), and the three per-drug tables are compared with each
other and with the published `lincs_cancer_sRGES.csv`. The comparison of state A
with state B is the quantity of interest: it is the run-to-run spread of the
published pipeline at the drug level.

Inputs
------
The authors' data archive: the landmark z-score matrix, `<cancer>_sig.csv`,
`all_lincs_score.csv`, `lincs_cancer_sRGES.csv` and the per-cancer cell-line
correlation table, all reached through the netcos `conf`/`loader` modules.
SEED_A, SEED_B and CANCERS below.

Outputs
-------
other_outputs/srges_tie_propagation_summary.tsv       one row per cancer x comparison
other_outputs/srges_tie_propagation_<cancer>.tsv      per drug: the three sRGES values

Usage
-----
Run with an interpreter that has pandas, numpy, scipy and pyreadr:

    python src/srges_tie_propagation.py

Conventions
-----------
RGES and sRGES are dimensionless and keep the Chen sign convention: the most
negative score is the strongest reversal, so the top of a ranking is taken with
`nsmallest`. Positions are 1-based and V is sorted before a and b are taken.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr
from scipy import stats

# --- paths and parameters ---------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
NETCOS_SRC = Path("/home/signorini/netcos/src")
sys.path.insert(0, str(NETCOS_SRC))

import conf  # noqa: E402
from loader import (  # noqa: E402
    cor_weights_for_disease,
    load_binchen_all_lincs_score,
    load_reference_full_sRGES,
)
from sRGES import compute_sRGES  # noqa: E402

LANDMARK_RDATA = conf.LINCS_BC_DATA / "lincs_signatures_cmpd_landmark.RData"
CANCERS = ["LIHC", "BRCA", "COAD"]
SEED_A, SEED_B = 101, 202
EXACT_TOLERANCE = 1e-12
TOP_K = (10, 100)
BLOCK = 2000


def disease_arms(cancer, gene_index):
    """Row positions of the up- and down-regulated landmark disease genes."""
    sig = pd.read_csv(conf.BC_DISEASE_DATA / cancer / f"{cancer}_sig.csv")
    sig = sig[sig["landmark"].notna()]
    sig["GeneID"] = sig["GeneID"].astype(str)
    up = sig.loc[sig["log2FoldChange"] > 0, "GeneID"]
    down = sig.loc[sig["log2FoldChange"] < 0, "GeneID"]
    return (np.array([gene_index[g] for g in up]),
            np.array([gene_index[g] for g in down]))


def ks_term(ranks, rows, r):
    """ks for one arm, over the columns of a rank block."""
    s = len(rows)
    j = np.arange(1, s + 1)[:, None]
    v = np.sort(ranks[rows, :], axis=0) / r
    a = np.max(j / s - v, axis=0)
    b = np.max(v - (j - 1) / s, axis=0)
    return np.where(a > b, a, -b)


def per_instance_rges(values, rows_up, rows_down, rng=None):
    """RGES of every column, ties broken at random when rng is given and by
    first occurrence otherwise."""
    r, n = values.shape
    out = np.empty(n)
    ladder = np.broadcast_to(np.arange(1, r + 1)[:, None], (r, 1))
    for start in range(0, n, BLOCK):
        block = -values[:, start:start + BLOCK]
        m = block.shape[1]
        if rng is None:
            order = np.argsort(block, axis=0, kind="stable")
        else:
            keys = rng.random((r, m))
            order = np.empty_like(block, dtype=np.intp)
            for k in range(m):
                order[:, k] = np.lexsort((keys[:, k], block[:, k]))
        ranks = np.empty_like(order)
        np.put_along_axis(ranks, order, np.broadcast_to(ladder, order.shape),
                          axis=0)
        out[start:start + m] = (ks_term(ranks, rows_up, r)
                                - ks_term(ranks, rows_down, r))
    return out


def srges_of(inp, scores, weights):
    """Per-drug sRGES under the driver of sRGES_all_cmpds.R."""
    table = inp.copy()
    table["RGES"] = scores
    return compute_sRGES(
        table, score_col="RGES",
        cell_lines=None,
        cell_line_weights=weights,
        apply_cor_weight=True,
        filter_is_gold=False,
        srges_diff_mode="binchen_r",
        restrict_to_valid_dose_time=False,
    )


def compare(x, y, label, cancer, level, n):
    d = np.abs(np.asarray(x) - np.asarray(y))
    return {
        "cancer": cancer,
        "level": level,
        "comparison": label,
        "n": n,
        "n_exact": int((d <= EXACT_TOLERANCE).sum()),
        "frac_exact": float((d <= EXACT_TOLERANCE).mean()),
        "mean_abs_diff": float(d.mean()),
        "median_abs_diff": float(np.median(d)),
        "max_abs_diff": float(d.max()),
        "pearson_r": float(stats.pearsonr(x, y)[0]),
        "spearman_rho": float(stats.spearmanr(x, y)[0]),
    }


def top_overlap(a, b, k):
    """Fraction of the k strongest reversals (most negative) shared."""
    ta = set(np.argsort(a, kind="stable")[:k])
    tb = set(np.argsort(b, kind="stable")[:k])
    return len(ta & tb) / k


def main():
    OOUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[load] {LANDMARK_RDATA}")
    mat = pyreadr.read_r(str(LANDMARK_RDATA))["lincs_signatures"]
    gene_index = {str(g): i for i, g in enumerate(mat.index)}
    col_index = {str(c): i for i, c in enumerate(mat.columns)}
    values = mat.to_numpy()
    print(f"       {values.shape[0]} genes x {values.shape[1]} signatures")

    rows = []
    for cancer in CANCERS:
        inp = load_binchen_all_lincs_score(cancer)
        inp["id"] = inp["id"].astype(str)
        cols = np.array([col_index[i] for i in inp["id"]])
        sub = values[:, cols]
        up, down = disease_arms(cancer, gene_index)

        det = per_instance_rges(sub, up, down)
        a = per_instance_rges(sub, up, down, np.random.default_rng(SEED_A))
        b = per_instance_rges(sub, up, down, np.random.default_rng(SEED_B))
        published = inp["RGES"].to_numpy()
        n_sig = len(published)

        rows.append(compare(det, published, "deterministic vs published",
                            cancer, "instance", n_sig))
        rows.append(compare(a, published, "state A vs published",
                            cancer, "instance", n_sig))
        rows.append(compare(b, published, "state B vs published",
                            cancer, "instance", n_sig))
        rows.append(compare(a, b, "state A vs state B",
                            cancer, "instance", n_sig))

        weights = cor_weights_for_disease(cancer)
        if weights is None:
            raise FileNotFoundError(f"no cell-line cor table for {cancer}")
        s_pub = srges_of(inp, published, weights)
        s_a = srges_of(inp, a, weights)
        s_b = srges_of(inp, b, weights)
        bundle = load_reference_full_sRGES(cancer)

        per_drug = (s_pub.rename(columns={"sRGES": "sRGES_published_instances"})
                    [["pert_iname", "n", "sRGES_published_instances"]]
                    .merge(s_a.rename(columns={"sRGES": "sRGES_state_A"})
                           [["pert_iname", "sRGES_state_A"]], on="pert_iname")
                    .merge(s_b.rename(columns={"sRGES": "sRGES_state_B"})
                           [["pert_iname", "sRGES_state_B"]], on="pert_iname")
                    .merge(bundle[["pert_iname", "sRGES"]]
                           .rename(columns={"sRGES": "sRGES_bundle"}),
                           on="pert_iname"))
        per_drug.to_csv(OOUT_DIR / f"srges_tie_propagation_{cancer}.tsv",
                        sep="\t", index=False)
        n_drugs = len(per_drug)

        pairs = [
            ("published instances vs bundle file",
             per_drug["sRGES_published_instances"], per_drug["sRGES_bundle"]),
            ("state A vs bundle file",
             per_drug["sRGES_state_A"], per_drug["sRGES_bundle"]),
            ("state B vs bundle file",
             per_drug["sRGES_state_B"], per_drug["sRGES_bundle"]),
            ("state A vs state B",
             per_drug["sRGES_state_A"], per_drug["sRGES_state_B"]),
        ]
        for label, x, y in pairs:
            row = compare(x.to_numpy(), y.to_numpy(), label, cancer, "drug",
                          n_drugs)
            for k in TOP_K:
                row[f"top{k}_overlap"] = top_overlap(x.to_numpy(),
                                                     y.to_numpy(), k)
            rows.append(row)

        print(f"  {cancer}: instances {n_sig}, drugs {n_drugs}, "
              f"instance A-vs-B max {rows[-5]['max_abs_diff']:.4f}, "
              f"drug A-vs-B max {rows[-1]['max_abs_diff']:.4f}")

    table = pd.DataFrame(rows)
    table.to_csv(OOUT_DIR / "srges_tie_propagation_summary.tsv",
                 sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(table.to_string(index=False))
    print(f"\nwritten: {OOUT_DIR / 'srges_tie_propagation_summary.tsv'}")


if __name__ == "__main__":
    main()
