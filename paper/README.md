# Paper and catalogue

[Article](HomometricSets.pdf) · [Standalone LaTeX](HomometricSets.tex) · [Catalogue](Catalogue.pdf) · [Catalogue LaTeX](Catalogue.tex) · [Verification guide](../verification/README.md)

## Build

Run `sh paper/build.sh` from the repository root or `sh build.sh` from this directory. The script uses Python 3.10 or later and pdfLaTeX with the AMS article class, Latin Modern, amssymb, mathtools, microtype, booktabs, geometry, TikZ and hyperref. The reference build used pdfTeX 1.40.26.

Each generated TeX file is self-contained. Two pdfLaTeX runs in an empty directory suffice. All references, figures and table bodies are included. No shell escape, external figures or code execution from TeX is needed.

## Editing the manuscript

Change the files under [src](src/). The build uses [flatten.py](flatten.py) to generate both exports, compiles them in `build/`, checks the logs and refreshes the PDFs. Edits to the standalone exports are overwritten.

| Part | Source |
| --- | --- |
| AMS style, author details, abstract and document order | [common.tex](src/common.tex), [article.tex](src/article.tex) |
| Theorem A and the two figures | [introduction.tex](src/introduction.tex), [figures.tex](src/figures.tex) |
| Canonical catalogue and transfer to the line | [templates.tex](src/templates.tex), [line.tex](src/line.tex) |
| Extremal fibres and arbitrary weights | [extremal.tex](src/extremal.tex), [general.tex](src/general.tex) |
| Proof of the computational classification | [search.tex](src/search.tex), [graphs.tex](src/graphs.tex), [enumeration.tex](src/enumeration.tex) |
| Checks and open questions | [verification.tex](src/verification.tex) |
| Appendices A and B | [divisors.tex](src/divisors.tex), [blocks.tex](src/blocks.tex) |
| Project history, AI use and references | [acknowledgments.tex](src/acknowledgments.tex), [references.tex](src/references.tex) |
| Catalogue and generated table inputs | [catalogue.tex](src/catalogue.tex), [tables](src/tables/) |

The [table generator](../verification/tables.py) derives the thirteen table inputs from the proof data. Use `sh verification/check.sh` at the repository root to verify them. To generate a fresh copy, run `HOMOMETRY_OUTPUT=../paper/src/tables python3 tables.py` inside `verification/` after reviewing the data changes.
