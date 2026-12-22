"""Draw the mapping between the four dose/time correction offsets of the sRGES
summarisation and the four (dose bin, time bin) cells that consume them.

Design
------
A schematic, not a data plot. The left column is the correction vector `diff`
in the order R gives it: `tapply(cmap_diff, paste(dose_bin, pert_time), mean)`
returns the group means keyed by the pasted strings, and those keys are sorted
as character, so the vector reads [high 24, high 6, low 24, low 6]. The right
block is the two-by-two table of (dose bin, time bin) cells together with the
`if` branch of `getsRGES` that each cell satisfies and the element that branch
adds. Arrows join each element to the cell that receives it.

Three facts the drawing has to carry: one cell receives its own estimate, two
receive another cell's, one matches no branch and receives nothing, and one
element of the vector is never selected.

The numeric value printed in each element box is the bucket mean recomputed for
LIHC from the authors' per-instance file, so no number in the figure is written
by hand. Branch line numbers are read from the fetched source file, not typed.

Inputs
------
<binchen_review>/sources/chen2017_code/RGES_paper_code_2017/core_functions.R
    the definition of getsRGES, from which the branch line numbers are read
Through `conf` and `loader` of the NetCoS source tree (path set below):
    <BC_DISEASE_DATA>/LIHC/all_lincs_score.csv   per-instance RGES, for the
                                                 four bucket means

Outputs
-------
imgs/fig1_offset_mapping.png
imgs/fig1_offset_mapping.pdf

Usage
-----
    cd /home/signorini/binchen_review/src && \
        PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 \
        /home/signorini/miniforge3/envs/drug_repurposing/bin/python \
        fig1_offset_mapping.py

Conventions
-----------
Dose bin "low" is pert_dose < 10 microM and "high" is pert_dose >= 10 microM;
time bin "short" is pert_time < 24 h and "long" is pert_time >= 24 h, matching
`getsRGES`. Offsets are in dimensionless RGES units.
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

NETCOS_SRC = Path("/home/signorini/netcos/src")
HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
IMG_DIR = PROJECT / "imgs"
CORE_R = (PROJECT / "sources" / "chen2017_code" / "RGES_paper_code_2017"
          / "core_functions.R")

sys.path.insert(0, str(NETCOS_SRC))

import lfs_style  # noqa: E402
from loader import (  # noqa: E402
    load_binchen_all_lincs_score,
    cor_weights_for_disease,
)
from sRGES import build_reference_diff  # noqa: E402

DIFF_DISEASE = "LIHC"
# The order in which R returns the tapply result: the pasted keys, sorted as
# character strings. "high 24" precedes "high 6" because "2" precedes "6".
R_ORDER = ["high 24", "high 6", "low 24", "low 6"]

BLUE = lfs_style.BEFORE
RED = lfs_style.AFTER
GREY = "#5a5a5a"
PALE = "#f2f2f2"
PALE_BLUE = "#dce4fa"
PALE_RED = "#fadcdc"


def branch_lines():
    """Line numbers of getsRGES and of its three `if` branches, read from the file."""
    text = CORE_R.read_text().splitlines()
    start = next(i for i, l in enumerate(text, 1)
                 if re.match(r"\s*getsRGES\s*<-\s*function", l))
    # the function's own closing brace is the first one at column 0
    end = next(i for i, l in enumerate(text[start:], start + 1)
               if l.rstrip() == "}")
    body = {i: text[i - 1] for i in range(start, end + 1)}
    out = {"def": start, "end": end}
    for i, line in body.items():
        m = re.search(r"sRGES\s*<-\s*sRGES\s*\+\s*diff\[(\d)\]", line)
        if m:
            # the `if` governing this assignment is the line above it
            cond = body[i - 1]
            dose = "low" if '"low"' in cond else "high"
            time = "short" if '"short"' in cond else "long"
            out[(dose, time)] = {"index": int(m.group(1)),
                                 "if_line": i - 1, "add_line": i}
    out["return_line"] = next(i for i, l in body.items() if "return(" in l)
    return out


def box(ax, x, y, w, h, text, *, facecolor, edgecolor, lw=1.1, fontsize=8.6,
        ls="solid", weight="normal"):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.012",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, linestyle=ls,
        zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fontsize, color="black", zorder=3, weight=weight,
            linespacing=1.45)


def arrow(ax, p0, p1, color, rad, ls="solid", lw=1.3):
    ax.add_patch(FancyArrowPatch(
        p0, p1, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
        mutation_scale=13, color=color, linewidth=lw, linestyle=ls, zorder=4))


def main():
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    lines = branch_lines()
    inst = load_binchen_all_lincs_score(DIFF_DISEASE)
    diff = build_reference_diff(inst, score_col="RGES").to_dict()
    assert list(diff.keys()) == R_ORDER, list(diff.keys())
    # The bins are threshold-defined, so the long bin is not only 24 h: list
    # the exposure times actually present in it rather than assuming. The set
    # taken is the one that reaches the summarisation, i.e. after the inner
    # join on the per-cancer cell-line table.
    weights = cor_weights_for_disease(DIFF_DISEASE)
    aggregated = inst[inst["cell_id"].isin(weights)]
    long_times = sorted({int(t) for t in aggregated["pert_time"].dropna().unique()
                         if t >= 24})

    # cell -> the diff element the code adds there, from the parsed source
    receives = {cell: R_ORDER[lines[cell]["index"] - 1]
                for cell in [("low", "short"), ("low", "long"), ("high", "short")]}
    owns = {("low", "short"): "low 6", ("low", "long"): "low 24",
            ("high", "short"): "high 6", ("high", "long"): "high 24"}
    unserved = [c for c in owns if c not in receives]
    unused = [b for b in R_ORDER if b not in receives.values()]
    # The per-bin correction gives every non-reference cell its own estimate
    # and leaves the reference cell — the one the pairs are measured against,
    # and the one with no branch — unshifted. Comparing the two assignments
    # cell by cell gives the number of cells whose value actually changes,
    # which is smaller than the number of cells not given their own offset.
    reference_cell = unserved[0]
    corrected = {c: owns[c] for c in owns if c != reference_cell}
    changed = [c for c in owns if receives.get(c) != corrected.get(c)]
    assert len(unserved) == 1 and len(unused) == 1, (unserved, unused)

    lfs_style.apply()
    fig, ax = plt.subplots(figsize=(11.4, 5.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # ---- left: the diff vector, in R's order -------------------------------
    ax.text(0.005, 0.955,
            "The correction model, as R builds it",
            fontsize=10.5, weight="bold", va="center")
    ax.text(0.005, 0.895,
            "diff <- tapply(cmap_diff, paste(dose_bin, pert_time), mean)\n"
            "sRGES_all_cmpds.R:41 — keys sorted as character strings",
            fontsize=8.2, va="center", family="monospace", color=GREY,
            linespacing=1.6)

    bw, bh = 0.265, 0.108
    bx = 0.012
    by = {}
    for k, name in enumerate(R_ORDER, start=1):
        y = 0.70 - (k - 1) * 0.142
        by[name] = y + bh / 2
        is_used = name in receives.values()
        box(ax, bx, y, bw, bh,
            f"diff[{k}]   “{name}”\nmean = {diff[name]:+.4f}",
            facecolor=PALE if is_used else "#ffffff",
            edgecolor="black" if is_used else GREY,
            ls="solid" if is_used else (0, (4, 2)),
            lw=1.1 if is_used else 0.9)
        if not is_used:
            ax.text(bx + bw + 0.012, y + bh / 2, "never\nselected",
                    fontsize=8, color=GREY, va="center", ha="left",
                    style="italic", linespacing=1.4)

    # ---- right: the four cells --------------------------------------------
    ax.text(0.455, 0.955,
            "The four instance cells of getsRGES, and what each one receives",
            fontsize=10.5, weight="bold", va="center")
    ax.text(0.455, 0.895,
            f"core_functions.R:{lines['def']}–{lines['end']}   "
            'pert_time < 24 → "short";  pert_dose < 10 μM → "low"',
            fontsize=8.2, va="center", family="monospace", color=GREY)

    cw, ch = 0.232, 0.255
    cx = {"short": 0.465, "long": 0.717}
    cy = {"low": 0.495, "high": 0.170}
    ax.text(cx["short"] + cw / 2, 0.810, "< 24 h   (“short”)",
            ha="center", fontsize=9.5, weight="bold")
    ax.text(cx["long"] + cw / 2, 0.810, "≥ 24 h   (“long”)",
            ha="center", fontsize=9.5, weight="bold")
    # Row labels sit to the right of the grid, clear of the arrows.
    ax.text(0.966, cy["low"] + ch / 2, "< 10 μM  (“low”)",
            ha="center", va="center", fontsize=9.5, weight="bold",
            rotation=-90)
    ax.text(0.966, cy["high"] + ch / 2, "≥ 10 μM  (“high”)",
            ha="center", va="center", fontsize=9.5, weight="bold",
            rotation=-90)

    anchors = {}
    for cell, own in owns.items():
        dose, time = cell
        x, y = cx[time], cy[dose]
        # The far column is entered from the top, so its arrow clears the
        # near column instead of crossing it.
        anchors[cell] = ((x + cw / 2, y + ch) if time == "long"
                         else (x, y + ch / 2))
        if cell in receives:
            got = receives[cell]
            correct = got == own
            colour = BLUE if correct else RED
            face = PALE_BLUE if correct else PALE_RED
            lnos = lines[cell]
            body = (f"core_functions.R:{lnos['if_line']}–{lnos['add_line']}\n"
                    f"sRGES + diff[{lnos['index']}]\n\n"
                    f"receives  “{got}”\n"
                    f"own estimate  “{own}”\n\n"
                    + ("own offset" if correct else "offset of another cell"))
        else:
            colour, face = GREY, "#ffffff"
            body = ("no branch matches\n"
                    "this (dose, time)\n\n"
                    "receives  nothing\n"
                    f"own estimate  “{own}”\n\n"
                    "no offset added")
        box(ax, x, y, cw, ch, body, facecolor=face, edgecolor=colour,
            lw=1.6, fontsize=8.4)

    # ---- arrows ------------------------------------------------------------
    for cell, got in receives.items():
        correct = got == owns[cell]
        arrow(ax, (bx + bw, by[got]), anchors[cell],
              BLUE if correct else RED,
              rad=-0.22 if cell[1] == "short" else -0.17)

    n_mis = sum(1 for c, g in receives.items() if g != owns[c])
    dose_label = {"low": "low-dose", "high": "high-dose"}
    time_label = {"short": "< 24 h", "long": "\u2265 24 h"}
    ref_label = (f"{dose_label[reference_cell[0]]} / "
                 f"{time_label[reference_cell[1]]}")
    ax.text(0.005, 0.058,
            "Cells given their own offset: "
            f"{len(receives) - n_mis} of {len(owns)}.   "
            f"Another cell\u2019s offset: {n_mis}.   "
            f"No offset: {len(unserved)}.   "
            f"Estimates never selected: {len(unused)} of {len(R_ORDER)} "
            f"(\u201c{unused[0]}\u201d).\n"
            f"Giving every non-reference cell its own estimate changes "
            f"{len(changed)} of the {len(owns)} cells: the {ref_label} cell is "
            "the reference cell, its own\n"
            f"estimate is {diff[owns[reference_cell]]:+.4f}, and it is "
            "unshifted under either assignment.\n"
            "The bins are threshold-defined: in the set reaching the "
            "summarisation the long bin holds the "
            + " and ".join(f"{t} h" for t in long_times) + " profiles.",
            fontsize=9, color="black", va="center", linespacing=1.6)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = IMG_DIR / f"fig1_offset_mapping.{ext}"
        fig.savefig(out)
        print(f"written: {out}")

    print("\nparsed branches:", {k: v for k, v in lines.items() if isinstance(k, tuple)})
    print("getsRGES at line", lines["def"], "returns at", lines["return_line"])
    print("cell -> receives:", receives)
    print("cell with no branch:", unserved, "| element never selected:", unused)
    print("cells whose value changes under the per-bin correction:", changed)
    print(f"{DIFF_DISEASE} bucket means:", {k: round(v, 7) for k, v in diff.items()})


if __name__ == "__main__":
    main()
