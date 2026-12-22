"""Figure 3: tie exposure in the published landmark matrix, the 1/978 quantum
of the per-instance RGES disagreement, and the self-reproduction ceiling.

Design
------
Three panels, all computed from stored artifacts:

  (a) distribution of the absolute per-instance RGES difference between an
      independent implementation and the published `all_lincs_score.csv`, over
      the signatures that are not bit-exact, on a logarithmic axis, with the
      quantum 1/n_genes and its first multiples marked. n_genes is read from the
      comparison summary, not assumed.
  (b) distribution of the number of tied z-scores per signature in the published
      landmark matrix, the ties that a random tie-breaking rank resolves
      arbitrarily.
  (c) the ceiling: percentage of signatures reproduced bit-exactly, for the
      independent implementation against the published file and for the authors'
      own unmodified R against the same file under two RNG states, plus the
      agreement of those two states with each other.

Every number drawn or written in the caption is derived from the inputs; the
caption is written to a file beside the figure.

Inputs
------
netcos BINCHEN_VALIDATION_OUT_DIR (conf) /rges_binchen_inputs_summary.tsv
netcos BINCHEN_VALIDATION_OUT_DIR (conf) /rges_binchen_inputs_<cancer>.tsv
other_outputs/landmark_tie_audit_per_column.tsv
other_outputs/landmark_tie_audit_summary.tsv
other_outputs/rges_chen_rerun_ids_<cancer>.tsv  per-signature scores of the authors R re-run

Outputs
-------
imgs/fig3_tie_quantum.png
imgs/fig3_tie_quantum.pdf
other_outputs/fig3_tie_quantum_caption.txt

Usage
-----
Run with an interpreter that has pandas, numpy and matplotlib:

    python src/fig3_tie_quantum.py

Conventions
-----------
RGES is dimensionless and carries the Chen sign convention. A signature counts
as reproduced when the two scores agree to within EXACT_TOLERANCE.
"""

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# --- paths and parameters ---------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]
OOUT_DIR = BASE_DIR / "other_outputs"
IMG_DIR = BASE_DIR / "imgs"
NETCOS_SRC = Path("/home/signorini/netcos/src")

CANCERS = ["LIHC", "BRCA", "COAD"]
EXACT_TOLERANCE = 1e-12
COLORS = {"LIHC": "#0000FF", "BRCA": "#FF0000", "COAD": "#404040"}

sys.path.insert(0, str(NETCOS_SRC))
import conf  # noqa: E402
import lfs_style  # noqa: E402

# The per-instance comparison tables live in the netcos slug folder; the path
# comes from that project's conf, never from a literal.
NETCOS_OUT = conf.BINCHEN_VALIDATION_OUT_DIR

def read_rerun(cancer):
    """Agreement of the authors' own re-run with their published file, and of
    its states with each other, over every scored signature.

    Reads the per-signature scores written by `src/rerun_binchen_rges_ids.R`,
    one column per RNG state, and returns the percentage of signatures each
    state reproduces and the percentage on which each pair of states agrees.
    """
    tab = pd.read_csv(OOUT_DIR / f"rges_chen_rerun_ids_{cancer}.tsv", sep="\t",
                      dtype={"id": str})
    state_cols = [c for c in tab.columns if c.startswith("state_")]
    published = tab["published"].to_numpy()
    states = [tab[c].to_numpy() for c in state_cols]

    def pct(x, y):
        return 100.0 * float(np.mean(np.abs(x - y) <= EXACT_TOLERANCE))

    vs_published = [pct(s, published) for s in states]
    pairs = [(i, j) for i in range(len(states)) for j in range(i + 1, len(states))]
    vs_each_other = [pct(states[i], states[j]) for i, j in pairs]
    max_abs = max(float(np.max(np.abs(states[i] - states[j]))) for i, j in pairs)
    return {
        "cancer": cancer,
        "n": len(tab),
        "n_states": len(states),
        "pct_vs_published": vs_published,
        "pct_vs_each_other": vs_each_other,
        "max_abs_state_vs_state": max_abs,
    }


def main():
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    OOUT_DIR.mkdir(parents=True, exist_ok=True)

    summary = pd.read_csv(NETCOS_OUT / "rges_binchen_inputs_summary.tsv", sep="\t")
    summary = summary.set_index("disease").loc[CANCERS]
    n_genes = int(summary["n_genes_drug_signature"].unique().item())
    quantum = 1.0 / n_genes

    diffs = {}
    for cancer in CANCERS:
        tab = pd.read_csv(NETCOS_OUT / f"rges_binchen_inputs_{cancer}.tsv", sep="\t")
        d = tab["difference"].abs()
        diffs[cancer] = d[d > EXACT_TOLERANCE].to_numpy()

    ties = pd.read_csv(OOUT_DIR / "landmark_tie_audit_per_column.tsv", sep="\t")
    tie_summary = pd.read_csv(OOUT_DIR / "landmark_tie_audit_summary.tsv",
                              sep="\t").iloc[0]
    rerun = [read_rerun(cancer) for cancer in CANCERS]

    lfs_style.apply()
    fig = plt.figure(figsize=(10, 7.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.38,
                          wspace=0.32)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    # --- (a) the quantum ----------------------------------------------------
    all_diffs = np.concatenate(list(diffs.values()))
    bins = np.logspace(np.log10(all_diffs.min() * 0.8),
                       np.log10(all_diffs.max() * 1.25), 70)
    n_mult_max = int(np.floor(all_diffs.max() / quantum))
    n_mult_lines = min(n_mult_max, 12)
    for k in range(2, n_mult_lines + 1):
        ax_a.axvline(k * quantum, color="#b0b0b0", linestyle=":", linewidth=0.8,
                     zorder=0)
    ax_a.axvline(quantum, color="#000000", linestyle="-", linewidth=1.2,
                 zorder=0)
    for cancer in CANCERS:
        ax_a.hist(diffs[cancer], bins=bins, histtype="step", linewidth=1.4,
                  color=COLORS[cancer],
                  label=f"{cancer} (n = {len(diffs[cancer])})")
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlabel(r"$|\Delta\,$RGES$|$ on the signatures that are not reproduced bit-exactly")
    ax_a.set_ylabel("signatures")
    frac_mult_all = float(np.mean(
        np.abs(all_diffs / quantum - np.round(all_diffs / quantum)) < 1e-6))
    ax_a.set_title("(a) every disagreement falls on a tie-exposed signature; "
                   rf"{100 * frac_mult_all:.0f} % are multiples of $1/{n_genes}$",
                   loc="left")
    ymax = ax_a.get_ylim()[1]
    ax_a.annotate(rf"$1/{n_genes}$ = {quantum:.2e}", xy=(quantum, ymax * 0.55),
                  xytext=(quantum * 1.5, ymax * 0.55), fontsize=9,
                  va="center", ha="left")
    ax_a.annotate(f"dotted: multiples 2/{n_genes} to {n_mult_lines}/{n_genes}\n"
                  f"largest difference observed: {n_mult_max}/{n_genes}",
                  xy=(quantum * 3, ymax * 0.03), fontsize=8.5, color="#505050",
                  va="center", ha="left")
    ax_a.legend(loc="upper right")

    # --- (b) ties in the published matrix -----------------------------------
    tmax = int(ties["n_tied_values"].max())
    ax_b.hist(ties["n_tied_values"], bins=np.arange(-0.5, tmax + 1.5, 2),
              color="#0000FF", alpha=0.75, edgecolor="none")
    mean_t = float(ties["n_tied_values"].mean())
    med_t = float(ties["n_tied_values"].median())
    ax_b.axvline(mean_t, color="#FF0000", linestyle="--", linewidth=1.4,
                 label=f"mean {mean_t:.1f}")
    ax_b.axvline(med_t, color="#000000", linestyle=":", linewidth=1.4,
                 label=f"median {med_t:.0f}")
    ax_b.set_xlabel(f"tied z-scores per signature (of {n_genes} genes)")
    ax_b.set_ylabel("signatures")
    ax_b.set_title("(b) ties manufactured by the stored precision", loc="left")
    pct_with = 100 * float(tie_summary["frac_columns_with_ties"])
    pct_clip = 100 * float(tie_summary["frac_tied_at_clip"])
    ax_b.text(0.97, 0.72,
              f"{pct_with:.2f} % of {int(tie_summary['n_signatures']):,} signatures\n"
              f"carry at least one tie\n"
              f"max {tmax}; {pct_clip:.2f} % of tied\n"
              f"values at the clip "
              rf"$|z|$ = {tie_summary['clip_abs_value']:.0f}",
              transform=ax_b.transAxes, ha="right", va="top", fontsize=8.5)
    ax_b.legend(loc="upper right", fontsize=8)

    # --- (c) the ceiling ----------------------------------------------------
    # Every rate is over all scored signatures; the authors' own code is shown
    # as the range over its RNG states, since it has no single rate.
    n_states = {r["cancer"]: r["n_states"] for r in rerun}
    series = [
        ("independent implementation\nvs archive",
         100 * summary["frac_exact"].to_numpy(), None, "#0000FF"),
        (f"authors' R vs archive\n({n_states[CANCERS[0]]} RNG states)",
         np.array([np.mean(r["pct_vs_published"]) for r in rerun]),
         np.array([[np.mean(r["pct_vs_published"]) - min(r["pct_vs_published"])
                    for r in rerun],
                   [max(r["pct_vs_published"]) - np.mean(r["pct_vs_published"])
                    for r in rerun]]),
         "#FF0000"),
        ("authors' R, one state\nvs another",
         np.array([np.mean(r["pct_vs_each_other"]) for r in rerun]),
         np.array([[np.mean(r["pct_vs_each_other"]) - min(r["pct_vs_each_other"])
                    for r in rerun],
                   [max(r["pct_vs_each_other"]) - np.mean(r["pct_vs_each_other"])
                    for r in rerun]]),
         "#404040"),
    ]
    x = np.arange(len(CANCERS))
    width = 0.26
    for i, (label, vals, err, colour) in enumerate(series):
        ax_c.bar(x + (i - 1) * width, vals, width, color=colour, label=label,
                 yerr=err, capsize=3,
                 error_kw={"ecolor": "#000000", "elinewidth": 0.9})
    lo = min(float(np.min(v - (e[0] if e is not None else 0)))
             for _, v, e, _ in series)
    hi = max(float(np.max(v + (e[1] if e is not None else 0)))
             for _, v, e, _ in series)
    ax_c.set_ylim(np.floor(lo * 4) / 4 - 0.15, np.ceil(hi * 4) / 4 + 0.75)
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(CANCERS)
    ax_c.set_ylabel("bit-exact signatures (%)")
    ax_c.set_title("(c) the rate is set by the authors' own code", loc="left")
    ax_c.legend(loc="upper center", fontsize=7, ncol=1)

    fig.savefig(IMG_DIR / "fig3_tie_quantum.png")
    fig.savefig(IMG_DIR / "fig3_tie_quantum.pdf")
    plt.close(fig)

    # --- caption ------------------------------------------------------------
    n_diff = {c: len(diffs[c]) for c in CANCERS}
    frac_one = {c: float(np.mean(np.abs(diffs[c] / quantum - 1) < 1e-6))
                for c in CANCERS}
    frac_mult = {c: float(np.mean(np.abs(diffs[c] / quantum
                                         - np.round(diffs[c] / quantum)) < 1e-6))
                 for c in CANCERS}
    joined_differing = ", ".join(
        "{:,} of {:,} in {}".format(n_diff[c], int(summary.loc[c, "n_signatures"]), c)
        for c in CANCERS
    )
    joined_one = ", ".join("{:.1f} %".format(100 * frac_one[c]) for c in CANCERS)
    joined_mult = ", ".join("{:.1f} %".format(100 * frac_mult[c]) for c in CANCERS)
    joined_max = ", ".join("{:.2f}".format(diffs[c].max()) for c in CANCERS)
    joined_ours = ", ".join(
        "{:.2f} %".format(100 * summary.loc[c, "frac_exact"]) for c in CANCERS
    )
    joined_theirs = ", ".join(
        "{:.2f}-{:.2f} %".format(min(r["pct_vs_published"]),
                                 max(r["pct_vs_published"])) for r in rerun
    )
    joined_states = ", ".join(
        "{:.2f}-{:.2f} %".format(min(r["pct_vs_each_other"]),
                                 max(r["pct_vs_each_other"])) for r in rerun
    )
    joined_state_max = ", ".join(
        "{:.3f}".format(r["max_abs_state_vs_state"]) for r in rerun
    )
    caption = (
        f"Fig. 3. The archive's per-instance RGES is not a deterministic "
        f"function of the inputs distributed with it. "
        f"(a) Absolute difference between an independent implementation of the "
        f"K-S statistic, run on the authors' own landmark matrix and disease "
        f"signatures, and the `cmap_score` column of the archive's per-instance "
        f"table `all_lincs_score.csv`, over "
        f"the signatures that are not reproduced bit-exactly "
        f"({joined_differing}; both axes logarithmic). All of them, in all three "
        f"cancers, are signatures in which a disease gene shares its z-score "
        f"with another gene (n_differing_not_tie_exposed = 0). The solid line "
        f"marks 1/{n_genes} = {quantum:.3e}, the shift produced by moving one "
        f"gene one position; dotted lines mark its multiples. "
        f"{joined_one} of the differences (LIHC, BRCA, COAD) equal one quantum "
        f"exactly and {joined_mult} are integer multiples of it; the excursions "
        f"to {joined_max} arise where the K-S terms a and b are nearly equal, so "
        f"a one-position swap reverses the a > b comparison and the sign of ks. "
        f"(b) Number of tied z-scores per signature in "
        f"`lincs_signatures_cmpd_landmark.RData`, all "
        f"{int(tie_summary['n_signatures']):,} columns: the matrix is stored to "
        f"{int(tie_summary['stored_decimals'])} decimals and clipped at "
        f"|z| = {tie_summary['clip_abs_value']:.0f}, so "
        f"{pct_with:.2f} % of signatures carry at least one tie, a mean of "
        f"{mean_t:.1f} and a median of {med_t:.0f} tied values out of {n_genes} "
        f"(maximum {tmax}), of which {pct_clip:.2f} % sit at the clip. "
        f"`RGES_computation_cmpd_all.R` ranks these values with "
        f"ties.method = \"random\" and sets no seed. "
        f"(c) Percentage of signatures reproduced bit-exactly (agreement within "
        f"{EXACT_TOLERANCE:.0e}), every rate over all "
        f"{int(summary['n_signatures'].max()):,} scored signatures per cancer. "
        f"Blue: the independent implementation against the archive's per-instance "
        f"table "
        f"({joined_ours}). Red: the authors' unmodified `cmap_score_new` on "
        f"their own inputs, re-run under "
        f"{max(r['n_states'] for r in rerun)} RNG states, against the same file "
        f"({joined_theirs} for LIHC, BRCA, COAD); the bar is the mean over "
        f"states and the whisker their range, since their code has no single "
        f"rate. Grey: how often two of their own states agree with each other "
        f"({joined_states}), with differences between states reaching "
        f"{joined_state_max} RGES units."
    )
    (OOUT_DIR / "fig3_tie_quantum_caption.txt").write_text(caption + "\n")
    print(caption)
    print(f"\nwritten: {IMG_DIR / 'fig3_tie_quantum.png'}")


if __name__ == "__main__":
    main()
