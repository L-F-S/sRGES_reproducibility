# The four experimentally validated LIHC compounds under the corrected dose/time offset mapping

Script: `/home/signorini/binchen_review/src/validated_compounds_under_correction.py`
Tables: `validated_compounds_reproduction_check.tsv`, `validated_compounds_under_correction.tsv`,
`validated_compounds_selection_context.tsv`, `srges_rank_overlap_binchen_r_vs_corrected.tsv`,
`srges_lihc_binchen_r_vs_corrected.tsv` (all in this folder).

## Which compounds, and where the article states them

Chen et al. (Nat. Commun. 8:16022, 2017), Results, "Experimental validation of drug hits for LIHC":

> We thus used sRGES to prioritize all compounds among the entire LINCS library consisting of over
> 66,000 compound profiles (Supplementary Data 6), and identified the top four compounds that have
> not been previously studied in LIHC: strophanthidin (sRGES: −0.49), carbonyl cyanide
> p-trifluoromethoxyphenylhydrazone (FCCP, sRGES: −0.45), CGK-733 (sRGES: −0.56) and pyrvinium
> pamoate (sRGES: −0.42; Fig. 5a and Supplementary Data 6).

and, in the same section:

> To test these four predicted candidate drug hits, we evaluated them for antiproliferative effects
> in vitro in a panel of five LIHC cell lines (HepG2, Huh7, Hep3B, PLC/PRF/5 and Hep40). The median
> IC50s of strophanthidin, FCCP, CGK-733 and pyrvinium pamoate are 0.72, 1.78, 3.18 and 0.07 μM,
> respectively.

Pyrvinium pamoate alone received the further in vivo work (colony formation, TOPflash reporter,
subcutaneous Huh7 xenograft; Fig. 6).

The four `pert_iname` strings in the LINCS tables are `strophanthidin`, `FCCP`, `CGK-733` and
`pyrvinium-pamoate`. The library carries a second, separate entry `pyrvinium` (3 instances); it is
scored here as well and reported separately, since it is not the entry whose published score the
article quotes.

## What was computed

Per-instance RGES is read from the authors' own `all_lincs_score.csv` for LIHC, so the
per-signature scoring is identical in both arms and only the summarisation differs. The
summarisation driver is that of `sRGES_all_cmpds.R`, the script that wrote the bundle's per-drug
file: cell-line `cor` weighting always on (instances from cell lines absent from the `cor` table
dropped), the dose/time window applied to the correction model only, the correction model built
before the cell-line join. The two arms differ only in the mapping from the four
(dose_bin, time_bin) cells to the four bucket means:

- `binchen_r` — the integer-indexed mapping of `getsRGES`, the one that reproduces the published file;
- `corrected` — the semantically matched mapping.

Sign convention: most negative sRGES = strongest reversal. Rank 1 is the most negative score;
percentile is `rank(pct=True) × 100` over all 12,024 scored drugs, so a lower percentile is a
stronger reversal.

## Validity gate (passed)

The `binchen_r` arm reproduces `data/BinChen2017/data/data/LIHC/lincs_cancer_sRGES.csv`:

| quantity | value |
|---|---|
| drugs in target / joined | 12,024 / 12,024 |
| instances aggregated / reference | 52,896 / 52,896 |
| drugs whose instance count differs | 0 |
| max per-drug \|difference\| | 5.551e-16 |
| mean per-drug \|difference\| | 1.794e-16 |

This is the known tolerance (≈5.6e-16 for LIHC). The script raises before scoring the corrected arm
if the gate fails.

## The four compounds under both mappings

12,024 drugs scored. sRGES in RGES units (dimensionless).

| compound | n instances | sRGES (SD6, published table) | sRGES `binchen_r` | rank | percentile | sRGES `corrected` | rank | percentile | Δ sRGES | Δ rank | Δ percentile |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CGK-733 | 14 | −0.5628 | −0.5638 | 23 | 0.191 % | −0.6289 | 21 | 0.175 % | −0.0651 | −2 | −0.017 |
| strophanthidin | 18 | −0.4892 | −0.4900 | 75 | 0.624 % | −0.5415 | 71 | 0.590 % | −0.0514 | −4 | −0.033 |
| FCCP | 25 | −0.4545 | −0.4549 | 167 | 1.389 % | −0.5023 | 144 | 1.198 % | −0.0475 | −23 | −0.191 |
| pyrvinium-pamoate | 55 | −0.4292 | −0.4296 | 281 | 2.337 % | −0.4977 | 160 | 1.331 % | −0.0681 | −121 | −1.006 |
| *pyrvinium* (separate entry) | 3 | −0.4285 | −0.4292 | 285 | 2.370 % | −0.4597 | 353 | 2.936 % | −0.0305 | +68 | +0.566 |

All four validated compounds score **more negative** under the correction, and all four **move up**
the ranking. Pyrvinium pamoate, the compound carried into the in vivo work, improves most in rank
(281 → 160); the other three move by 2 to 23 places. No validated compound loses top-percentile
standing under the correction: the worst-placed of the four is at the 2.34th percentile before and
the 1.33rd percentile after.

The article's quoted values round the published-table values, except pyrvinium pamoate, quoted as
−0.42 against a tabulated −0.4292 (truncation rather than rounding; the separate `pyrvinium` entry,
−0.4285, truncates the same way).

## How much the ranking as a whole moves

| k | shared members between the two top-k lists | overlap |
|---|---|---|
| 10 | 7 | 0.70 |
| 50 | 41 | 0.82 |
| 100 | 79 | 0.79 |

Over all 12,024 drugs: Spearman ρ 0.9922, Pearson r 0.9913, mean \|Δ sRGES\| 0.0422, max
\|Δ sRGES\| 0.1301, max \|Δ rank\| 2,048 (median \|Δ rank\| 191).

Three of the ten top-ranked entries are replaced: `BRD-K07339740`, `BRD-K55851396` and
`BRD-K91617567` leave the top 10; `skimmianine`, `BRD-K49791723` and `BRD-K64754843` enter it.

So the correction reorders the head of the LIHC ranking appreciably — roughly a fifth to a third of
top-k membership turns over — while the four validated compounds move in the favourable direction
within it.

## sRGES rank is not the selection procedure

The article says the four are "the top four compounds **that have not been previously studied in
LIHC**", and the Fig. 5a caption says "Compounds were selected based on their sRGES, **and novelty
in LIHC**". A filter beyond the ranking therefore operated, and the ranks confirm it: the four sit
at positions 23, 75, 167 and 281 of 12,024, not 1 to 4. Of the 280 entries scoring better than
pyrvinium pamoate under `binchen_r`, 212 are unnamed `BRD-` codes and 68 are named compounds
(8,634 of the 12,024 scored entries are unnamed `BRD-` codes). The novelty/annotation screen that
produced the shortlist is not reconstructible from the published material, so no claim should be
made that the sRGES ranking alone determined which compounds were tested — nor, conversely, that a
different ranking would have changed the shortlist, since the screen is the dominant filter.

## Reading

The defect changes the scores without overturning the article's validated results. Under the
corrected mapping every one of the four experimentally validated compounds scores more strongly and
ranks higher than it did in the published analysis; the conclusion that these four are top reversal
candidates for LIHC is unaffected, and pyrvinium pamoate — the one taken to the xenograft — is the
compound the correction favours most. This is a genuine mitigating fact and the Discussion should
state it plainly.

It does not make the defect inconsequential. The same correction turns over 3 of the top 10, 9 of
the top 50 and 21 of the top 100 of the LIHC ranking, and moves individual drugs by up to 2,048
places and 0.13 sRGES units; where the 6 h and 24 h offsets differ more than they do here, the
movement is larger still (the project's ALS case study: Spearman 0.92 between the two arms,
edaravone percentile 36 → 15). The honest statement is that the defect is
consequential for the ranking and inconsequential for the particular four compounds the authors
happened to validate — and that the second half of that sentence rests on an unreconstructible
novelty screen as much as on the score.
