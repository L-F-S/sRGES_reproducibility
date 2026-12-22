"""Test whether the signatures we fail to reproduce, but which the authors' own
code reproduced under every random state tried, form a distinct class or are
the expected tail of a coin flip.

Design
------
Their per-instance RGES is not a deterministic function of their published
inputs: tied z-scores are broken with `ties.method = "random"` and no seed. Of
the signatures our implementation does not reproduce, some are reproduced by
their own code under one of the random states tried and some under all of them.
A signature reproduced under all states could mean either that their published
value is stable there and ours is wrong, or simply that a per-state coin flip
came up the same way every time.

The two readings make different predictions about the number of states, out of
those tried, that reproduce the published value. If the signatures we fail on
are ones where their code reproduces the published value with probability p per
draw, that count is Binomial(n_states, p). The script fits p by its maximum
likelihood estimate (the mean reproduced fraction) and compares the observed
counts with the binomial expectation by a chi-square goodness-of-fit test. The
same distribution is also reported over all tie-exposed signatures, as the
reference against which the selected set is read.

Inputs
------
other_outputs/rges_chen_rerun_ids_<cancer>.tsv   per-signature published value
                                                 and the value their code
                                                 returns under each state
<netcos>/other_outputs/validations/binchen2017/rges_binchen_inputs_<cancer>.tsv
                                                 per-signature our value, their
                                                 published value, and whether a
                                                 disease gene shares its
                                                 z-score with another gene
CANCERS, TOL below.

Outputs
-------
other_outputs/tie_failure_seed_distribution.tsv   one row per cancer: the
                                                  observed counts by number of
                                                  reproducing states, the
                                                  binomial expectation, the
                                                  fitted p and the chi-square
                                                  test

Usage
-----
    cd /home/signorini/binchen_review/src && \
        PYTHONDONTWRITEBYTECODE=1 \
        /home/signorini/miniforge3/envs/drug_repurposing/bin/python \
        tie_failure_seed_distribution.py

Conventions
-----------
A signature counts as reproduced when the absolute difference from the
published value is at or below TOL. RGES is dimensionless.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJECT = Path(__file__).resolve().parent.parent
OOUT_DIR = PROJECT / "other_outputs"
NETCOS_OUT = Path("/home/signorini/netcos/other_outputs/validations/binchen2017")

CANCERS = ["LIHC", "BRCA", "COAD"]
STATES = ["state_101", "state_202", "state_303"]
TOL = 1e-12


def reproducing_state_count(theirs, ids):
    """Per signature, how many random states reproduce the published value."""
    sub = theirs.loc[ids]
    return sum(((sub[s] - sub["published"]).abs() <= TOL).astype(int)
               for s in STATES)


def main():
    rows = []
    for cancer in CANCERS:
        ours = pd.read_csv(NETCOS_OUT / f"rges_binchen_inputs_{cancer}.tsv",
                           sep="\t")
        theirs = pd.read_csv(OOUT_DIR / f"rges_chen_rerun_ids_{cancer}.tsv",
                             sep="\t").set_index("id")

        failing = sorted(ours.loc[ours["difference"].abs() > TOL, "id"])
        k = reproducing_state_count(theirs, failing)
        n, m = len(failing), len(STATES)
        observed = np.array([int((k == j).sum()) for j in range(m + 1)])

        # Maximum-likelihood p for Binomial(m, p) from the mean reproduced
        # fraction, then the expected counts under that fit.
        p_hat = float(k.sum()) / (m * n)
        expected = n * stats.binom.pmf(np.arange(m + 1), m, p_hat)
        chi2, pval = stats.chisquare(observed, expected, ddof=1)

        te = sorted(ours.loc[ours["tie_exposed"], "id"])
        k_te = reproducing_state_count(theirs, te)

        rows.append({
            "cancer": cancer,
            "n_states": m,
            "n_ours_fail": n,
            **{f"n_states_reproducing_{j}": int(observed[j])
               for j in range(m + 1)},
            **{f"expected_binomial_{j}": round(float(expected[j]), 1)
               for j in range(m + 1)},
            "p_hat_per_state": p_hat,
            "chi2": chi2,
            "chi2_p_value": pval,
            "n_tie_exposed": len(te),
            "frac_tie_exposed_reproduced_by_all_states":
                float((k_te == m).mean()),
        })

    out = pd.DataFrame(rows)
    path = OOUT_DIR / "tie_failure_seed_distribution.tsv"
    out.to_csv(path, sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(out.to_string(index=False))
    print(f"\nwritten: {path}")
    print("\nReading: a chi-square p-value that does not reject means the "
          "signatures reproduced under every state are the expected tail of a "
          "per-state coin flip, not a distinct class.")


if __name__ == "__main__":
    main()
