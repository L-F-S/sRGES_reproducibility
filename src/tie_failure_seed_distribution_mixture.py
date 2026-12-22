"""Whether the three-seed reproduction counts need a residual class, or only a
per-signature reproduction probability that is not constant.

Design
------
`tie_failure_seed_distribution.py` tabulates, for the signatures an independent
implementation fails to reproduce, how many of three states of the authors' own
code return the published value, and compares that distribution with
Binomial(3, p_hat) where p_hat is pooled over signatures. That null assumes
every failing signature has the same reproduction probability.

It does not. The resampling of `rerun_binchen_rges_attainability.R` measures the
probability per signature, from 100 draws of their own code, and it ranges over
most of the unit interval. A mixture of binomials with those probabilities — a
Poisson-binomial over heterogeneous p — is the correct null, and it predicts
more weight in the tails and in the intermediate counts than the pooled one.

This script compares the observed three-seed distribution with both nulls:

  pooled     Binomial(3, p_hat), p_hat pooled over signatures
  mixture    sum_i C(3,k) p_i^k (1 - p_i)^(3-k), p_i from the 100-draw resampling

and reports the chi-square of each against the observed counts. Expectations are
sums over signatures, so no signature is fitted. The two tests do not share
degrees of freedom: the pooled null estimates p_hat from the counts under test
(4 - 1 - 1 = 2), while the mixture takes its p_i from an independent 100-draw
experiment and fits nothing here (4 - 1 = 3).

Inputs
------
other_outputs/rges_chen_rerun_ids_<cancer>.tsv          the three states
other_outputs/tie_failure_attainability_R_<cancer>.tsv  p_i over 100 draws
conf.BINCHEN_VALIDATION_OUT_DIR/rges_binchen_inputs_<cancer>.tsv

Outputs
-------
other_outputs/tie_failure_seed_distribution_mixture.tsv   one row per cancer

Usage
-----
    python src/tie_failure_seed_distribution_mixture.py

Conventions
-----------
A state reproduces a signature when its score and the published score agree to
within EXACT_TOLERANCE. Degrees of freedom are 2 for the pooled null, which fits
p_hat to the counts under test, and 3 for the mixture, which fits nothing here.
"""

import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
NETCOS_SRC = Path("/home/signorini/netcos/src")
sys.path.insert(0, str(NETCOS_SRC))

import conf  # noqa: E402

NETCOS_OUT = conf.BINCHEN_VALIDATION_OUT_DIR
CANCERS = ["LIHC", "BRCA", "COAD"]
EXACT_TOLERANCE = 1e-12
N_SEEDS = 3


def main():
    rows = []
    for cancer in CANCERS:
        ours = pd.read_csv(NETCOS_OUT / f"rges_binchen_inputs_{cancer}.tsv",
                           sep="\t", dtype={"id": str})
        failing = ours[ours["difference"].abs() > EXACT_TOLERANCE][["id"]]

        states = pd.read_csv(OOUT_DIR / f"rges_chen_rerun_ids_{cancer}.tsv",
                             sep="\t", dtype={"id": str})
        states = failing.merge(states, on="id", validate="one_to_one")
        state_cols = [c for c in states.columns if c.startswith("state_")]
        reproduces = np.abs(states[state_cols].to_numpy()
                            - states[["published"]].to_numpy()) <= EXACT_TOLERANCE
        n_reproducing = reproduces.sum(axis=1)
        observed = np.array([(n_reproducing == k).sum()
                             for k in range(N_SEEDS + 1)], dtype=float)

        draws = pd.read_csv(
            OOUT_DIR / f"tie_failure_attainability_R_{cancer}.tsv",
            sep="\t", dtype={"id": str})
        draws = failing.merge(draws, on="id", validate="one_to_one")
        p = (draws["n_states_equal_published"] / draws["n_states"]).to_numpy()

        p_hat = float(n_reproducing.mean() / N_SEEDS)
        n = len(failing)
        pooled = np.array([n * comb(N_SEEDS, k) * p_hat ** k
                           * (1 - p_hat) ** (N_SEEDS - k)
                           for k in range(N_SEEDS + 1)])
        mixture = np.array([
            float(np.sum(comb(N_SEEDS, k) * p ** k * (1 - p) ** (N_SEEDS - k)))
            for k in range(N_SEEDS + 1)])

        def chi2(expected, dof):
            stat = float(np.sum((observed - expected) ** 2 / expected))
            return stat, float(stats.chi2.sf(stat, dof))

        # Degrees of freedom differ between the two nulls, because only one of
        # them estimates a parameter from the counts being tested. The pooled
        # null fits p_hat to those counts: 4 cells - 1 (total) - 1 (p_hat) = 2,
        # matching `tie_failure_seed_distribution.py`, which uses
        # `chisquare(..., ddof=1)`. The mixture takes its p_i from an
        # independent 100-draw experiment and fits nothing here, so it keeps
        # 4 - 1 = 3.
        chi_pooled, p_pooled = chi2(pooled, N_SEEDS - 1)
        chi_mix, p_mix = chi2(mixture, N_SEEDS)

        row = {
            "cancer": cancer,
            "n_ours_fail": n,
            "p_hat_pooled": p_hat,
            "p_i_mean": float(p.mean()),
            "p_i_sd": float(p.std(ddof=1)),
            "p_i_min": float(p.min()),
            "p_i_max": float(p.max()),
            "n_p_i_equal_one": int((p == 1).sum()),
            "dof_pooled": N_SEEDS - 1,
            "chi2_pooled": chi_pooled,
            "chi2_p_pooled": p_pooled,
            "dof_mixture": N_SEEDS,
            "chi2_mixture": chi_mix,
            "chi2_p_mixture": p_mix,
        }
        for k in range(N_SEEDS + 1):
            row[f"observed_{k}"] = int(observed[k])
            row[f"expected_pooled_{k}"] = float(pooled[k])
            row[f"expected_mixture_{k}"] = float(mixture[k])
        rows.append(row)
        print(f"  {cancer}: observed {observed.astype(int).tolist()} | pooled "
              f"chi2 {chi_pooled:.2f} (p {p_pooled:.4f}) | mixture chi2 "
              f"{chi_mix:.2f} (p {p_mix:.4f}) | p_i sd {p.std(ddof=1):.3f}")

    table = pd.DataFrame(rows)
    table.to_csv(OOUT_DIR / "tie_failure_seed_distribution_mixture.tsv",
                 sep="\t", index=False)
    print(f"\nwritten: "
          f"{OOUT_DIR / 'tie_failure_seed_distribution_mixture.tsv'}")


if __name__ == "__main__":
    main()
