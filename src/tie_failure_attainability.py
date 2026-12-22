"""Whether the published score of the signatures an independent implementation
fails to reproduce is forced, or merely one draw of the authors' tie-breaking.

Design
------
`tie_failure_intersection.py` compares our failing signatures with those the
authors' own code fails to reproduce under three RNG states, and finds a few
hundred of ours outside that set. Three draws are few: a signature whose score
is unforced can still return the published value three times by chance, so the
outside set is inflated by the number of states drawn, not only by any genuine
disagreement.

This script separates the two. For our failing signatures only — a few thousand
per cancer, so many states are cheap — the per-instance RGES is recomputed under
N_STATES independent random tie-breakings of the same ranking rule, and each
signature is classified by

  n_states_equal_published   how often the draw returns the published value
  n_states_equal_ours        how often it returns ours
  n_states_distinct          how many distinct values the score takes

A signature whose published value is forced returns it in every state and never
returns ours; one whose published value is a draw returns other values, ours
among them. The count that decides containment is the number of our failing
signatures for which every state returns the published value and none returns
ours: those are disagreements of the implementation rather than of the tie
break, and that count does not shrink as states are added.

The ranking, the K-S terms and the sign rule are those of `cmap_score_new`,
with ties broken at random as `ties.method = "random"` does.

Inputs
------
The authors' landmark matrix and `<cancer>_sig.csv`, through the netcos conf;
conf.BINCHEN_VALIDATION_OUT_DIR/rges_binchen_inputs_<cancer>.tsv for the failing
ids and our scores; N_STATES and SEED below.

Outputs
-------
other_outputs/tie_failure_attainability_summary.tsv      one row per cancer
other_outputs/tie_failure_attainability_<cancer>.tsv     one row per failing signature

Usage
-----
    python src/tie_failure_attainability.py

Conventions
-----------
RGES is dimensionless and keeps the Chen sign convention. Positions are 1-based
and V is sorted before a and b are taken.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
NETCOS_SRC = Path("/home/signorini/netcos/src")
sys.path.insert(0, str(NETCOS_SRC))

import conf  # noqa: E402

NETCOS_OUT = conf.BINCHEN_VALIDATION_OUT_DIR
LANDMARK_RDATA = conf.LINCS_BC_DATA / "lincs_signatures_cmpd_landmark.RData"
CANCERS = ["LIHC", "BRCA", "COAD"]
EXACT_TOLERANCE = 1e-12
N_STATES = 200
SEED = 20261220


def disease_arms(cancer, gene_index):
    sig = pd.read_csv(conf.BC_DISEASE_DATA / cancer / f"{cancer}_sig.csv")
    sig = sig[sig["landmark"].notna()]
    sig["GeneID"] = sig["GeneID"].astype(str)
    up = sig.loc[sig["log2FoldChange"] > 0, "GeneID"]
    down = sig.loc[sig["log2FoldChange"] < 0, "GeneID"]
    return (np.array([gene_index[g] for g in up]),
            np.array([gene_index[g] for g in down]))


def ks_term(ranks, rows, r):
    s = len(rows)
    j = np.arange(1, s + 1)[:, None]
    v = np.sort(ranks[rows, :], axis=0) / r
    a = np.max(j / s - v, axis=0)
    b = np.max(v - (j - 1) / s, axis=0)
    return np.where(a > b, a, -b)


def rges_one_state(values, rows_up, rows_down, rng):
    """RGES of every column under one random tie-breaking."""
    r, n = values.shape
    keys = rng.random((r, n))
    neg = -values
    ranks = np.empty((r, n), dtype=np.intp)
    ladder = np.arange(1, r + 1)
    for k in range(n):
        order = np.lexsort((keys[:, k], neg[:, k]))
        ranks[order, k] = ladder
    return ks_term(ranks, rows_up, r) - ks_term(ranks, rows_down, r)


def main():
    print(f"[load] {LANDMARK_RDATA}")
    mat = pyreadr.read_r(str(LANDMARK_RDATA))["lincs_signatures"]
    gene_index = {str(g): i for i, g in enumerate(mat.index)}
    col_index = {str(c): i for i, c in enumerate(mat.columns)}
    values = mat.to_numpy()
    print(f"       {values.shape[0]} genes x {values.shape[1]} signatures")

    rows = []
    for cancer in CANCERS:
        ours = pd.read_csv(NETCOS_OUT / f"rges_binchen_inputs_{cancer}.tsv",
                           sep="\t", dtype={"id": str})
        failing = ours[ours["difference"].abs() > EXACT_TOLERANCE].copy()
        cols = np.array([col_index[i] for i in failing["id"]])
        sub = values[:, cols]
        up, down = disease_arms(cancer, gene_index)

        published = failing["RGES_binchen"].to_numpy()
        ours_score = failing["RGES_ours"].to_numpy()
        rng = np.random.default_rng(SEED)
        n_pub = np.zeros(len(failing), dtype=int)
        n_ours = np.zeros(len(failing), dtype=int)
        seen = [set() for _ in range(len(failing))]
        for _ in range(N_STATES):
            s = rges_one_state(sub, up, down, rng)
            n_pub += np.abs(s - published) <= EXACT_TOLERANCE
            n_ours += np.abs(s - ours_score) <= EXACT_TOLERANCE
            for k, v in enumerate(s):
                seen[k].add(round(float(v), 12))

        n_distinct = np.array([len(x) for x in seen])
        always_published = (n_pub == N_STATES)
        never_ours = (n_ours == 0)
        hard_core = always_published & never_ours

        per_sig = failing[["id", "RGES_binchen", "RGES_ours", "difference",
                           "tie_exposed"]].copy()
        per_sig["n_states_equal_published"] = n_pub
        per_sig["n_states_equal_ours"] = n_ours
        per_sig["n_states_distinct_values"] = n_distinct
        per_sig.to_csv(OOUT_DIR / f"tie_failure_attainability_{cancer}.tsv",
                       sep="\t", index=False)

        row = {
            "cancer": cancer,
            "n_states": N_STATES,
            "n_ours_failing": len(failing),
            "n_published_value_not_forced": int((n_pub < N_STATES).sum()),
            "frac_published_value_not_forced": float((n_pub < N_STATES).mean()),
            "n_our_value_drawn_at_least_once": int((n_ours > 0).sum()),
            "frac_our_value_drawn_at_least_once": float((n_ours > 0).mean()),
            "n_always_published": int(always_published.sum()),
            "n_hard_core_never_ours": int(hard_core.sum()),
            "median_n_distinct_values": float(np.median(n_distinct)),
            "max_n_distinct_values": int(n_distinct.max()),
            "median_frac_states_equal_published": float(
                np.median(n_pub / N_STATES)),
            "min_frac_states_equal_published": float(
                (n_pub / N_STATES).min()),
        }
        rows.append(row)
        print(f"  {cancer}: {len(failing)} failing; published value not forced "
              f"for {row['n_published_value_not_forced']}; our value drawn at "
              f"least once for {row['n_our_value_drawn_at_least_once']}; hard "
              f"core {row['n_hard_core_never_ours']}")

    table = pd.DataFrame(rows)
    table.to_csv(OOUT_DIR / "tie_failure_attainability_summary.tsv", sep="\t",
                 index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(table.to_string(index=False))
    print(f"\nwritten: {OOUT_DIR / 'tie_failure_attainability_summary.tsv'}")


if __name__ == "__main__":
    main()
