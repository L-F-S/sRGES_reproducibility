# sRGES reproducibility

Code, derived tables and figures supporting a reproduction of the Reverse Gene
Expression Score (RGES) and its per-drug summary (sRGES) of Chen *et al.* (2017),
and the implementation defects found from that footing.

The pipeline is reproduced from the authors' own released code and data archive:
the per-drug summarisation to double-precision round-off, and the per-instance
score for about 96.4 % of signatures, which is the rate their own code reaches on
the same signatures.

## Layout

| path | contents |
|---|---|
| `src/` | the comparison harnesses, the analyses and the figure scripts |
| `other_outputs/` | every derived table, and the per-analysis notes |
| `imgs/` | the figures, as PNG and PDF |

## Upstream material, which this repository does not redistribute

Each item must be fetched from its source:

- the reference implementation, `Bin-Chen-Lab/RGES` at commit
  `af7fa59649dbc5dfa21b59f5446ea743ba236438` (6 July 2017);
- the Bioconductor package `octad`, release 1.16.0 (23 November 2026);
- the authors' data archive, named in their data-availability statement as
  Synapse accession `syn6182429`;
- Supplementary Data 5, 6 and 8 of Chen *et al.* (2017).

Analyses read these from a local copy. Paths are set as module constants at the
top of each script.

## Running

The scripts take their parameters from constants rather than a command line, and
are run individually, for example:

    python src/sd8_median_recipes.py
    python src/compare_rges_binchen_inputs.py

The re-runs of the authors' own R require R 4.4.2 with `plyr`:

    Rscript src/rerun_binchen_rges_ids.R

A `run_all.sh` reproducing every table and figure from the upstream material is
still to be written; until it exists, the per-script invocations above are the
reproduction path.

Python 3.11 with numpy 2.3.1, pandas 2.3.0, scipy 1.16.0, pyreadr 0.5.3 and
openpyxl 3.1.5.

## What each harness isolates

Each script feeds the authors' own inputs through one stage, so that a
disagreement is attributable to that stage alone:

- `compare_rges_binchen_inputs.py` — their landmark matrix and disease signature
  through our Kolmogorov–Smirnov statistic, isolating the score arithmetic;
- `srges_replication_attribution.py`, `fig2_offset_enumeration.py` — the dose and
  time offset assignment, enumerated exhaustively;
- `rerun_binchen_rges_ids.R`, `rerun_binchen_rges_attainability.R` — the authors'
  own `cmap_score_new` under controlled random-number-generator states;
- `landmark_tie_audit.py`, `ks_equality_audit.py` — the tie structure of the
  published matrix and the proximity of the two K–S terms;
- `srges_tie_propagation.py`, `srges_tie_rank_shift.py` — how tie noise
  propagates into the per-drug score and its ranking;
- `sd8_median_recipes.py`, `sd8_median_alternatives.py` — the supplementary IC50
  median column against every aggregation in the released code, and against
  alternatives outside it;
- `correction_direction_audit.py`, `validated_compounds_under_correction.py` —
  the direction of the correction, and where the experimentally validated
  compounds fall under each offset mapping.

## Licence

Not yet set. The upstream material retains its own terms.
