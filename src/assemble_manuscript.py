"""Assemble the manuscript from its section files.

Design
------
Each section is a Markdown file in paper/sections/. Everything from the
`## Gaps and uncertainties` heading to the end of a file is internal working
material and is removed. Sections are concatenated in the order given below;
the supplement is written as a separate document.

The script reports a word count per section and for the whole manuscript, and
checks the manuscript against a list of phrases that must not appear in it.
Those checks encode decisions taken while drafting:

- "published sRGES" is banned, because the published table (Supplementary
  Data 6) is a different run from the archive file that is reproduced;
- "read by nothing" and "no script reads" are banned in favour of "never
  referenced", the supplementary column being loaded but never referenced;
- the development-repository commit of the octad package is banned in favour
  of the Bioconductor release;
- "score more negative" is banned as a statement about the validated
  compounds, the correction being one-directional for every compound;
- the internal gaps heading must not survive anywhere.

A failed check is reported, not silently corrected.

Inputs
------
The section files, and the figures in imgs/.

Outputs
-------
paper/manuscript.md    the main text, front matter through availability
paper/supplement.md    the supplementary methods
Both are regenerated from the sections on every run.

Usage
-----
    python src/assemble_manuscript.py
"""

import re
import sys
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[1]
SECTION_DIR = BASE_DIR / "paper" / "sections"
PAPER_DIR = BASE_DIR / "paper"

MAIN_ORDER = [
    "00_front_matter.md",
    "01_introduction.md",
    "02_methods.md",
    "03_1_reproduction.md",
    "03_2_offsets.md",
    "03_3_nondeterminism.md",
    "03_4_sd8_median.md",
    "03_5_permutation_null.md",
    "03_6_consequences.md",
    "04_discussion.md",
    "05_availability.md",
]
SUPPLEMENT_ORDER = ["S1_supplementary_methods.md"]

GAPS_HEADING = re.compile(r"^#+\s*Gaps and uncertainties", re.MULTILINE)

# Hard errors: unambiguous violations of decisions taken while drafting.
BANNED = [
    (r"published\s+sRGES", "SD6 is the published table and is a different run from the archive file reproduced"),
    (r"published\s+(mapping|per-drug)", "say 'integer-indexed mapping'; 'published' points at the table we cannot reproduce"),
    (r"read by nothing", "the column is loaded by many scripts; write 'never referenced'"),
    (r"no script reads", "same: write 'never referenced'"),
    (r"fdd2c341", "cite the Bioconductor release 1.16.0, not the development checkout"),
    (r"0\.1\.02", "development version string; cite Bioconductor 1.16.0"),
    (r"score more negative", "the correction is one-directional; the informative quantity is rank"),
    (r"Gaps and uncertainties", "internal working material must not reach the manuscript"),
    (r"4,?246 against", "union over three seeds vs a single run is not like-for-like"),
    (r"96\.0\u201396\.4|96\.02\s*%", "superseded subsample rate; the full-set figure is 96.24-96.43 %"),
    (r"5,?000[- ]signature subsample|subsample of 5,?000", "superseded; the re-run covers all 66 510 signatures"),
]

# Warnings: usually fine, occasionally the same conflation. Judgment required,
# so these are reported but do not fail the assembly.
WARN = [
    (r"published\s+(table|value|values|scores?|file|signature|output)\b",
     "check this names SD8 or the article's own numbers, not the archive file we reproduce"),
    (r"\bconfined to\b", "set containment is refuted; attainability containment is the established claim"),
    (r"\bceiling\b", "must be the rate-level form, never a claim about the same signatures"),
]


def strip_gaps(text):
    """Drop the internal gaps block and anything after it."""
    match = GAPS_HEADING.search(text)
    body = text[: match.start()] if match else text
    # Sections sometimes end with their own horizontal rule; the joiner adds one.
    body = re.sub(r"(\n\s*-{3,}\s*)+$", "", body.rstrip())
    return body.rstrip() + "\n"


def body_words(text):
    """Word count of the prose, ignoring fenced code blocks and table rules."""
    without_code = re.sub(r"```.*?```", " ", text, flags=re.DOTALL)
    without_rules = re.sub(r"^\s*\|[-: |]+\|\s*$", " ", without_code, flags=re.MULTILINE)
    return len(without_rules.split())


def assemble(order, out_path, label):
    pieces, counts, missing = [], [], []
    for name in order:
        path = SECTION_DIR / name
        if not path.exists():
            missing.append(name)
            continue
        text = strip_gaps(path.read_text())
        counts.append((body_words(text), name))
        pieces.append(text)

    out_path.write_text("\n\n---\n\n".join(pieces))
    total = sum(w for w, _ in counts)

    print(f"\n{label} -> {out_path}")
    for words, name in counts:
        print(f"  {words:6d}  {name}")
    print(f"  {total:6d}  TOTAL")
    for name in missing:
        print(f"  MISSING: {name}")
    return out_path.read_text(), total, missing


def check_patterns(text, label, patterns, kind):
    failures = []
    for pattern, reason in patterns:
        for match in re.finditer(pattern, text, flags=re.IGNORECASE):
            start = max(0, match.start() - 60)
            end = min(len(text), match.end() + 60)
            context = " ".join(text[start:end].split())
            failures.append((pattern, reason, context))
    print(f"\n{kind} check on {label}: {len(failures)} hit(s)")
    for pattern, reason, context in failures:
        print(f"  [{pattern}] {reason}\n      ...{context}...")
    return failures


def check_figures():
    expected = [
        "fig1_offset_mapping",
        "fig2_offset_enumeration",
        "fig3_tie_quantum",
    ]
    print("\nFigures:")
    missing = []
    for stem in expected:
        png = BASE_DIR / "imgs" / f"{stem}.png"
        pdf = BASE_DIR / "imgs" / f"{stem}.pdf"
        state = "ok" if png.exists() and pdf.exists() else "MISSING"
        if state != "ok":
            missing.append(stem)
        print(f"  {state:8s} {stem}")
    return missing


def main():
    PAPER_DIR.mkdir(parents=True, exist_ok=True)
    main_text, main_total, main_missing = assemble(
        MAIN_ORDER, PAPER_DIR / "manuscript.md", "Main text"
    )
    assemble(SUPPLEMENT_ORDER, PAPER_DIR / "supplement.md", "Supplement")

    failures = check_patterns(main_text, "manuscript.md", BANNED, "Hard-error")
    check_patterns(main_text, "manuscript.md", WARN, "Warning (judgment)")
    fig_missing = check_figures()

    print(f"\nMain text total: {main_total} words")
    problems = len(failures) + len(main_missing) + len(fig_missing)
    print(f"Problems: {problems}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
