"""Whether the signatures an independent implementation fails to reproduce are
the same signatures the authors' own code fails to reproduce.

Design
------
Two failing sets are compared, per cancer, over the same 66 510 published
signatures.

  ours    the signatures whose RGES differs from the published `cmap_score`
          column by more than EXACT_TOLERANCE, from the per-signature table of
          `compare_rges_binchen_inputs.py`.
  theirs  the signatures the authors' own `cmap_score_new`, re-run on their own
          inputs under each RNG state, fails to reproduce. Because that code
          breaks ties at random, a signature can fail under one state and not
          under another, so the set is reported per state and as a union over
          states; the union is the fair comparator for a containment claim, and
          the intersection over states is the stricter one.

The decisive quantity is `n_ours_outside_theirs_union`: our failures that the
authors' code reproduces under every state tried. Those would be disagreements
of our implementation, not of their tie-breaking. A second quantity,
`n_theirs_union_outside_ours`, counts signatures their own code loses that our
deterministic tie break happens to get right; it is expected to be non-zero and
carries no claim about either implementation.

Also reported, from the same per-state scores: the signatures whose score is
identical across all states and still differs from the published value, which
would be reproducible disagreements rather than tie noise.

Inputs
------
other_outputs/rges_chen_rerun_ids_<cancer>.tsv   from src/rerun_binchen_rges_ids.R
conf.BINCHEN_VALIDATION_OUT_DIR/rges_binchen_inputs_<cancer>.tsv

Outputs
-------
other_outputs/tie_failure_intersection.tsv       one row per cancer
other_outputs/tie_failure_outliers_<cancer>.tsv  the ids outside the union, if any

Usage
-----
    python src/tie_failure_intersection.py

Conventions
-----------
Signature ids are strings. A signature counts as reproduced when the two scores
agree to within EXACT_TOLERANCE; RGES is dimensionless.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
NETCOS_SRC = Path("/home/signorini/netcos/src")
sys.path.insert(0, str(NETCOS_SRC))

import conf  # noqa: E402

NETCOS_OUT = conf.BINCHEN_VALIDATION_OUT_DIR
CANCERS = ["LIHC", "BRCA", "COAD"]
EXACT_TOLERANCE = 1e-12


def main():
    rows = []
    for cancer in CANCERS:
        theirs = pd.read_csv(OOUT_DIR / f"rges_chen_rerun_ids_{cancer}.tsv",
                             sep="\t", dtype={"id": str})
        ours = pd.read_csv(NETCOS_OUT / f"rges_binchen_inputs_{cancer}.tsv",
                           sep="\t", dtype={"id": str})

        merged = theirs.merge(ours[["id", "difference", "tie_exposed"]],
                              on="id", how="inner", validate="one_to_one")
        if len(merged) != len(ours):
            raise ValueError(
                f"{cancer}: {len(merged)} ids joined of {len(ours)} scored; "
                f"the two tables must cover the same signatures"
            )

        state_cols = [c for c in theirs.columns if c.startswith("state_")]
        published = merged["published"].to_numpy()
        fail_by_state = {
            c: np.abs(merged[c].to_numpy() - published) > EXACT_TOLERANCE
            for c in state_cols
        }
        fails_union = np.logical_or.reduce(list(fail_by_state.values()))
        fails_all = np.logical_and.reduce(list(fail_by_state.values()))
        ours_fail = merged["difference"].abs().to_numpy() > EXACT_TOLERANCE

        state_scores = merged[state_cols].to_numpy()
        constant_across_states = np.all(
            np.abs(state_scores - state_scores[:, [0]]) <= EXACT_TOLERANCE,
            axis=1)
        stable_and_wrong = constant_across_states & fails_union

        # Our own score, and whether their code reaches it under some state:
        # the positive form of containment, undiluted by how many states were
        # drawn. `difference` is ours minus published.
        ours_score = published + merged["difference"].to_numpy()
        matched_by_state = np.any(
            np.abs(state_scores - ours_score[:, None]) <= EXACT_TOLERANCE,
            axis=1)

        outside = ours_fail & ~fails_union
        if outside.any():
            merged.loc[outside, ["id", "published", "difference",
                                 "tie_exposed"] + state_cols].assign(
                matched_by_some_state=matched_by_state[outside],
                states_vary=~constant_across_states[outside]).to_csv(
                OOUT_DIR / f"tie_failure_outliers_{cancer}.tsv",
                sep="\t", index=False)

        row = {
            "cancer": cancer,
            "n_signatures": len(merged),
            "n_states": len(state_cols),
            "n_ours_fail": int(ours_fail.sum()),
            "n_theirs_fail_union": int(fails_union.sum()),
            "n_theirs_fail_all_states": int(fails_all.sum()),
            "n_intersection_union": int((ours_fail & fails_union).sum()),
            "n_ours_outside_theirs_union": int(outside.sum()),
            "frac_ours_inside_theirs_union": float(
                (ours_fail & fails_union).sum() / ours_fail.sum()),
            "n_theirs_union_outside_ours": int((fails_union & ~ours_fail).sum()),
            "n_intersection_all_states": int((ours_fail & fails_all).sum()),
            "n_stable_across_states_and_differing": int(stable_and_wrong.sum()),
            "n_ours_fail_not_tie_exposed": int(
                (ours_fail & ~merged["tie_exposed"].to_numpy()).sum()),
            "n_ours_fail_with_state_variation": int(
                (ours_fail & ~constant_across_states).sum()),
            "n_ours_fail_matched_by_some_state": int(
                (ours_fail & matched_by_state).sum()),
            "frac_ours_fail_matched_by_some_state": float(
                (ours_fail & matched_by_state).sum() / ours_fail.sum()),
        }
        for c in state_cols:
            row[f"n_fail_{c}"] = int(fail_by_state[c].sum())
        rows.append(row)
        print(f"  {cancer}: ours {row['n_ours_fail']}, theirs(union) "
              f"{row['n_theirs_fail_union']}, intersection "
              f"{row['n_intersection_union']}, ours outside "
              f"{row['n_ours_outside_theirs_union']}")

    table = pd.DataFrame(rows)
    table.to_csv(OOUT_DIR / "tie_failure_intersection.tsv", sep="\t",
                 index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(table.to_string(index=False))
    print(f"\nwritten: {OOUT_DIR / 'tie_failure_intersection.tsv'}")


if __name__ == "__main__":
    main()
