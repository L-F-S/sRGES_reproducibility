"""Build reading copies of the manuscript and supplement for the house PDF tool.

Design
------
Two things in the authored Markdown are meant for LaTeX rather than for a reader:
the citation markers ([@t:Key], [@p:Key], [@a:Key]) and the absence of image
links, the figures being carried only by caption paragraphs that begin
"**Fig. N.**".

This script resolves both against the same sources LaTeX uses, so the reading
copy and the typeset copy say the same thing: markers become author-year prose
built from the BibTeX entry, and each figure caption is preceded by its image.

Inputs
------
paper/manuscript.md, paper/supplement.md, sources/chen2017_reproduction.bib,
and the figures in imgs/.

Outputs
-------
paper/reading/manuscript.md, paper/reading/supplement.md, and the PDFs built
from them by the house builder. Regenerated on every run.

Usage
-----
    python src/md2reading.py
"""

import re
import subprocess
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[1]
PAPER_DIR = BASE_DIR / "paper"
OUT_DIR = PAPER_DIR / "reading"
BIB = BASE_DIR / "sources" / "chen2017_reproduction.bib"
BUILDER = Path("/home/signorini/netcos/ai-team-skills/writer/run/tools/build_report_pdf.sh")

FIGURES = {"1": "fig1_offset_mapping", "2": "fig2_offset_enumeration", "3": "fig3_tie_quantum"}


def bib_entries():
    """Map each BibTeX key to the author-year string a reader expects."""
    text = BIB.read_text()
    entries = {}
    for block in re.split(r"\n@", text)[1:]:
        key = re.match(r"[a-zA-Z]+\{([^,]+),", block)
        if not key:
            continue
        author = re.search(r"\n\s*author\s*=\s*\{(.+?)\}\s*,\s*\n", block, re.DOTALL)
        year = re.search(r"\n\s*year\s*=\s*\{?(\d{4})", block)
        if author:
            first = author.group(1).split(" and ")[0]
            surname = first.split(",")[0].strip() if "," in first else first.split()[-1].strip()
            surname = surname.replace("\\", "").replace('"', "")
            many = " and " in author.group(1)
        else:
            surname, many = key.group(1).split("_")[0], False
        entries[key.group(1)] = (surname, "et al. " if many else "", year.group(1) if year else "n.d.")
    return entries


def resolve(text, entries):
    """Citation markers to readable author-year prose."""
    def one(match):
        parts, out, kind = match.group(1).split(";"), [], "p"
        for part in parts:
            m = re.fullmatch(r"\s*@([tpa]):([A-Za-z0-9_]+)\s*", part)
            if not m:
                return match.group(0)
            kind, key = m.group(1), m.group(2)
            surname, etal, year = entries.get(key, (key, "", "n.d."))
            if kind == "t":
                out.append(f"{surname} {etal}({year})".replace("  ", " "))
            elif kind == "a":
                out.append(f"{surname} {etal}".strip())
            else:
                out.append(f"{surname} {etal}{year}".replace("  ", " ").replace(" 2", ", 2"))
        if kind == "p":
            return "(" + "; ".join(out) + ")"
        return ", ".join(out)

    return re.sub(r"\[((?:\s*@[tpa]:[A-Za-z0-9_]+\s*;?)+)\]", one, text)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    entries = bib_entries()

    for name, title in (("manuscript", "Reproducing RGES and sRGES"),
                        ("supplement", "Supplementary Methods")):
        md = (PAPER_DIR / f"{name}.md").read_text()
        md = resolve(md, entries)
        md = re.sub(
            r"\*\*Fig\.\s*([123])\.\*\*(.*)",
            lambda m: f"![Fig. {m.group(1)}](../../imgs/{FIGURES[m.group(1)]}.png)\n\n"
                      f"**Fig. {m.group(1)}.**{m.group(2)}",
            md,
        )
        out_md = OUT_DIR / f"{name}.md"
        out_md.write_text(md)
        left = len(re.findall(r"\[@[tpa]:", md))
        print(f"{name}: {md.count('![Fig.')} figures, {left} unresolved markers")
        subprocess.run(["bash", str(BUILDER), str(out_md), str(OUT_DIR / f"{name}.pdf"), title],
                       check=True, cwd=BASE_DIR)


if __name__ == "__main__":
    main()
