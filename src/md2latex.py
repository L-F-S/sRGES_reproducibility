"""Convert the assembled manuscript and supplement into LaTeX for TeXstudio or Overleaf.

Design
------
The Markdown is authored with its own section numbering ("3.2 Mis-indexed dose and
time offsets") and the text refers to those numbers throughout, so sections are
emitted unnumbered and the numbers are kept as written. LaTeX numbering would
renumber the headings and silently break every cross-reference in the prose.

Figures are not linked from the Markdown: each caption is a paragraph beginning
"**Fig. N.**". Such a paragraph is turned into a figure environment with the
corresponding PDF from imgs/, so the image appears where its caption is.

Pipe tables become booktabs tabulars. A table whose first cell is bold is given a
header rule. Fenced code becomes a listing in a fixed-width font.

Unicode is mapped to LaTeX: scientific notation first (6.2 × 10⁻¹⁶ becomes
$6.2 \\times 10^{-16}$), then the remaining symbols individually, so that a
superscript run is never split.

Inputs
------
paper/manuscript.md, paper/supplement.md, the figures in imgs/, and the BibTeX
in sources/chen2017_reproduction.bib.

Outputs
-------
paper/latex/main.tex        the manuscript
paper/latex/supplement.tex  the supplement
paper/latex/refs.bib        a copy of the bibliography
paper/latex/figs/*.pdf      the figures, copied
Each output is regenerated on every run; edit the Markdown, not the LaTeX.

Usage
-----
    python src/md2latex.py
"""

import re
import shutil
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[1]
PAPER_DIR = BASE_DIR / "paper"
OUT_DIR = PAPER_DIR / "latex"
IMG_DIR = BASE_DIR / "imgs"
BIB_SRC = BASE_DIR / "sources" / "chen2017_reproduction.bib"

FIGURES = {
    "1": "fig1_offset_mapping",
    "2": "fig2_offset_enumeration",
    "3": "fig3_tie_quantum",
}

SUPERSCRIPT = {"¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5",
               "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁰": "0", "⁻": "-"}

SYMBOLS = [
    ("\u00a0", " "), ("—", "---"), ("–", "--"),
    ("×", r"$\times$"), ("−", r"$-$"), ("≥", r"$\ge$"), ("≤", r"$\le$"),
    ("≈", r"$\approx$"), ("→", r"$\to$"), ("∩", r"$\cap$"),
    ("Δ", r"$\Delta$"), ("χ", r"$\chi$"), ("ρ", r"$\rho$"), ("µ", r"$\mu$"),
    ("§", r"\S"), ("⟨", r"$\langle$"), ("⟩", r"$\rangle$"),
    ("“", "``"), ("”", "''"), ("‘", "`"), ("’", "'"), ("…", r"\ldots{}"),
]

# p with a combining circumflex, written by one of the analysis scripts
COMBINING_HAT = re.compile(r"(\w)\u0302")

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}

\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage[margin=2.5cm]{geometry}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{caption}
\usepackage{longtable}
\usepackage{array}
\usepackage{amsmath}
\usepackage{textcomp}
\usepackage{microtype}
\usepackage[authoryear,round]{natbib}
\usepackage[hidelinks]{hyperref}
\usepackage{xcolor}
\usepackage{fancyvrb}
\usepackage[none]{hyphenat}
\usepackage{ragged2e}

\setlength{\parskip}{0.6em}
\setlength{\parindent}{0pt}
\renewcommand{\arraystretch}{1.15}
\graphicspath{{figs/}}

% Sections are unnumbered: the author's own numbering is kept in the headings,
% because the prose refers to it throughout.
\setcounter{secnumdepth}{0}
"""


def escape(text):
    """Escape LaTeX specials, leaving already-emitted math alone."""
    out = []
    for ch in text:
        if ch in "&%$#_{}":
            out.append("\\" + ch)
        elif ch == "~":
            out.append(r"\textasciitilde{}")
        elif ch == "^":
            out.append(r"\textasciicircum{}")
        elif ch == "\\":
            out.append(r"\textbackslash{}")
        else:
            out.append(ch)
    return "".join(out)


def unicode_to_latex(text):
    """Scientific notation first, then the remaining symbols."""
    def sci(match):
        mantissa, exponent = match.group(1), match.group(2)
        digits = "".join(SUPERSCRIPT.get(c, c) for c in exponent)
        return f"${mantissa} \\times 10^{{{digits}}}$"

    text = re.sub(r"(\d[\d.,\u2009]*)\s*×\s*10([⁻¹²³⁴⁵⁶⁷⁸⁹⁰]+)", sci, text)
    text = re.sub(r"10([⁻¹²³⁴⁵⁶⁷⁸⁹⁰]+)",
                  lambda m: "$10^{%s}$" % "".join(SUPERSCRIPT.get(c, c) for c in m.group(1)), text)
    text = re.sub(r"([⁴⁵⁶⁷⁸⁹⁰¹²³]+)",
                  lambda m: "$^{%s}$" % "".join(SUPERSCRIPT.get(c, c) for c in m.group(1)), text)
    text = COMBINING_HAT.sub(lambda m: r"$\hat{%s}$" % m.group(1), text)
    for src, dst in SYMBOLS:
        text = text.replace(src, dst)
    return text


CITE_CMD = {"t": "citet", "p": "citep", "a": "citeauthor"}


def citations(text):
    """[@t:Key], [@p:Key], [@a:Key] and [@p:A; @p:B] to natbib commands."""
    def one(match):
        body = match.group(1)
        keys, kind = [], "p"
        for part in body.split(";"):
            m = re.fullmatch(r"\s*@([tpa]):([A-Za-z0-9_]+)\s*", part)
            if not m:
                return match.group(0)
            kind, key = m.group(1), m.group(2)
            keys.append(key)
        return "\\%s{%s}" % (CITE_CMD[kind], ",".join(keys))

    return re.sub(r"\[((?:\s*@[tpa]:[A-Za-z0-9_]+\s*;?)+)\]", one, text)


def inline(text):
    """Inline Markdown to LaTeX, protecting code spans from escaping."""
    spans = []

    def stash(match):
        spans.append(match.group(1))
        return f"\x00{len(spans) - 1}\x00"

    text = re.sub(r"`([^`]+)`", stash, text)
    # citations are translated before escaping, then held aside: the keys contain
    # underscores, which escaping would turn into \_ and the key would no longer match
    cites = []

    def hold(match):
        cites.append(citations(match.group(0)))
        return f"\x01{len(cites) - 1}\x01"

    text = re.sub(r"\[(?:\s*@[tpa]:[A-Za-z0-9_]+\s*;?)+\]", hold, text)
    text = escape(text)
    text = unicode_to_latex(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"\\textbf{\1}", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"\\textit{\1}", text)
    # straight quotes render as two right-quotes in LaTeX; pair them properly
    text = re.sub(r'"([^"]*)"', r"``\1''", text)

    def restore(match):
        code = spans[int(match.group(1))]
        return r"\texttt{%s}" % escape(code.replace("\u2013", "-")).replace("-", "\\=/")

    text = re.sub(r"\x00(\d+)\x00", restore, text)
    text = re.sub(r"\x01(\d+)\x01", lambda m: cites[int(m.group(1))], text)
    return text.replace("\\=/", "-")


def table(rows):
    """A pipe table as a booktabs tabular."""
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    cells = [r for r in cells if not all(re.fullmatch(r":?-{2,}:?", c) for c in r)]
    if not cells:
        return ""
    ncol = max(len(r) for r in cells)
    cells = [r + [""] * (ncol - len(r)) for r in cells]
    head, body = cells[0], cells[1:]
    spec = "l" + "r" * (ncol - 1) if ncol > 1 else "l"
    lines = [r"\begin{center}", r"\small", r"\begin{tabular}{%s}" % spec, r"\toprule"]
    lines.append(" & ".join(inline(c) for c in head) + r" \\")
    lines.append(r"\midrule")
    for row in body:
        lines.append(" & ".join(inline(c) for c in row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{center}"]
    return "\n".join(lines)


def figure(number, caption):
    stem = FIGURES[number]
    return "\n".join([
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=\textwidth]{%s}" % stem,
        r"\caption*{%s}" % inline(caption),
        r"\end{figure}",
    ])


def convert(md, title, is_supplement=False):
    lines = md.split("\n")
    out, i = [], 0
    in_code = False
    code_buf = []

    while i < len(lines):
        line = lines[i]

        if line.strip().startswith("```"):
            if in_code:
                out.append(r"\begin{Verbatim}[fontsize=\small,frame=single,framesep=3mm]")
                out.extend(code_buf)
                out.append(r"\end{Verbatim}")
                code_buf, in_code = [], False
            else:
                in_code = True
            i += 1
            continue
        if in_code:
            code_buf.append(line)
            i += 1
            continue

        if re.fullmatch(r"\s*-{3,}\s*", line):
            i += 1
            continue

        heading = re.match(r"^(#{1,4})\s+(.*)$", line)
        if heading:
            depth, text = len(heading.group(1)), heading.group(2).strip()
            if text.lower() in {"front matter", "title", "abstract"}:
                i += 1
                continue
            cmd = {1: "section", 2: "subsection", 3: "subsubsection"}.get(depth, "paragraph")
            out.append("\\%s*{%s}" % (cmd, inline(text)))
            i += 1
            continue

        if line.strip().startswith("|"):
            block = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                block.append(lines[i])
                i += 1
            out.append(table(block))
            continue

        bullet = re.match(r"^\s*[-*]\s+(.*)$", line)
        if bullet:
            items = []
            while i < len(lines):
                m = re.match(r"^\s*[-*]\s+(.*)$", lines[i])
                if not m:
                    break
                items.append(m.group(1))
                i += 1
            out.append(r"\begin{itemize}\setlength{\itemsep}{0.2em}")
            out.extend(r"\item " + inline(it) for it in items)
            out.append(r"\end{itemize}")
            continue

        if line.strip().startswith(">"):
            quote = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                quote.append(lines[i].strip().lstrip(">").strip())
                i += 1
            out.append(r"\begin{quote}\itshape " + inline(" ".join(quote)) + r"\end{quote}")
            continue

        if not line.strip():
            out.append("")
            i += 1
            continue

        # a paragraph: gather it, then decide whether it is a figure caption
        para = []
        while i < len(lines) and lines[i].strip() and not lines[i].strip().startswith(("|", "#", ">", "```")) \
                and not re.match(r"^\s*[-*]\s+", lines[i]) and not re.fullmatch(r"\s*-{3,}\s*", lines[i]):
            para.append(lines[i].strip())
            i += 1
        text = " ".join(para)
        fig = re.match(r"^\*\*Fig\.\s*([123])\.\*\*\s*(.*)$", text)
        if fig and not is_supplement:
            out.append(figure(fig.group(1), "\\textbf{Fig. %s.} %s" % (fig.group(1), fig.group(2))))
        else:
            out.append(inline(text))
        out.append("")

    body = "\n".join(out)
    body = re.sub(r"\n{3,}", "\n\n", body)
    return body


def split_front_matter(md):
    """Return (title, abstract, rest) from the manuscript's front matter."""
    title = ""
    m = re.search(r"^## Title\s*\n+\*\*(.+?)\*\*", md, re.MULTILINE)
    if m:
        title = m.group(1).strip()
    abstract = ""
    m = re.search(r"^## Abstract\s*\n(.*?)(?=^---|\Z)", md, re.MULTILINE | re.DOTALL)
    if m:
        abstract = m.group(1).strip()
    rest = md
    if m:
        rest = md[m.end():]
    return title, abstract, rest


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "figs").mkdir(exist_ok=True)

    for stem in FIGURES.values():
        for ext in (".pdf", ".png"):
            src = IMG_DIR / f"{stem}{ext}"
            if src.exists():
                shutil.copy2(src, OUT_DIR / "figs" / src.name)
    if BIB_SRC.exists():
        shutil.copy2(BIB_SRC, OUT_DIR / "refs.bib")

    md = (PAPER_DIR / "manuscript.md").read_text()
    title, abstract, rest = split_front_matter(md)

    main_tex = [PREAMBLE,
                r"\title{%s}" % inline(title),
                r"\author{Lorenzo Federico Signorini}",
                r"\date{\today}",
                r"\begin{document}",
                r"\maketitle",
                r"\begin{abstract}",
                convert(abstract, title).strip(),
                r"\end{abstract}",
                convert(rest, title),
                r"\bibliographystyle{abbrvnat}",
                r"\bibliography{refs}",
                r"\end{document}"]
    (OUT_DIR / "main.tex").write_text("\n\n".join(main_tex) + "\n")

    sup = (PAPER_DIR / "supplement.md").read_text()
    sup_tex = [PREAMBLE,
               r"\title{Supplementary Methods\\\large %s}" % inline(title),
               r"\author{Lorenzo Federico Signorini}",
               r"\date{\today}",
               r"\begin{document}",
               r"\maketitle",
               convert(sup, title, is_supplement=True),
               r"\end{document}"]
    if "cite" in sup_tex[-2]:
        sup_tex[-1:] = [r"\bibliographystyle{abbrvnat}", r"\bibliography{refs}", r"\end{document}"]
    (OUT_DIR / "supplement.tex").write_text("\n\n".join(sup_tex) + "\n")

    for name in ("main.tex", "supplement.tex"):
        text = (OUT_DIR / name).read_text()
        print(f"{name}: {len(text.splitlines())} lines, "
              f"{text.count(chr(92) + 'section')} sections, "
              f"{text.count('begin{tabular}')} tables, "
              f"{text.count('includegraphics')} figures")
    leftovers = sorted({c for c in (OUT_DIR / "main.tex").read_text() if ord(c) > 126})
    print("non-ascii left in main.tex:", leftovers if leftovers else "none")


if __name__ == "__main__":
    main()
