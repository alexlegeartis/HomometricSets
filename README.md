# Homometric sets of six, seven and eight points in cyclic groups

Alexey Kravatskiy<br>
MIRIAI (Moscow Independent Research Institute of Artificial Intelligence)<br>
*Research and writing assisted by OpenAI ChatGPT*

[Paper](paper/HomometricSets.pdf) · [Standalone TeX](paper/HomometricSets.tex) · [Catalogue](paper/Catalogue.pdf) · [Sources](paper/src/) · [Verification](verification/README.md)

How many chords can have exactly the same interval counts? Identify pitch-class sets under transposition and inversion. With eight notes in a division of the octave into 36 equal steps, one interval multiset has **twelve** realizations. No division of the octave admits a thirteenth at this weight.

The paper studies the same question for subsets of any cyclic group. A *fibre* is the set of inequivalent realizations of one multiset of distances. A *template* describes a pair of different realizations using linear expressions in free parameters and one parameter of prescribed order.

| Points | Possible nontrivial fibre sizes | First order attaining the maximum | Cyclic templates | Real-line templates |
| --- | --- | --- | --- | --- |
| 6 | 2, 3, 4, 5 | 31 | 37 | 1 |
| 7 | 2, 3, 4, 5, 6, 8 | 36 | 265 | 6 |
| 8 | 2, 3, 4, 5, 6, 8, 10, 12 | 36 | 1,637 | 17 |

Theorem A gives the classification and exact counts for every group order. Theorem B establishes uniqueness of the irredundant reduced catalogue for arbitrary fixed weight. Theorems C–E treat the line, extremal fibres and classes that split into two blocks. At nine points the construction gives fourteen realizations. The paper leaves the upper bound open.

## Reconstruct the examples

Run from the repository root with Python 3.10 or later. These examples use only the standard library.

~~~sh
python3 verification/homometry.py fibre 36 0 1 3 6 12 15 19 27
python3 verification/homometry.py fibre 31 0 1 3 8 12 18
python3 verification/homometry.py counts 8 12 24 36 48 71 240
~~~

The first two commands reconstruct all twelve bracelets of Figure 1 and all five of Figure 2. The last evaluates the polynomials of Appendix A and prints the number of distance multisets for each nontrivial fibre size. The machine-readable catalogues are [six points](verification/templates6.json), [seven points](verification/templates7.json) and [eight points](verification/templates8.json).

## Build and verification

| Directory | Contents | Run from the repository root |
| --- | --- | --- |
| [paper/](paper/README.md) | Article and catalogue, standalone LaTeX exports and modular sources | `sh paper/build.sh` |
| [verification/](verification/README.md) | Search, certificates, exact counts, direct enumerators and table checks | `sh verification/check.sh` |

The short check assumes the stored gap graphs and counting polynomials. To reconstruct the all-orders computation, run the following in sequence on a Linux system with GNU Make, GNU C++17 and OpenMP.

~~~sh
make -C verification THREADS=4 regenerate
make -C verification THREADS=4 all
~~~

The [verification guide](verification/README.md) maps the programs to the proofs and describes the additional searches. The paper reports a computer-assisted proof. The code and manuscript have not undergone independent peer review or formal verification.

## How the project developed

The author asked ChatGPT for an overview of current research and open problems in mathematical music theory. Of the problems it identified, he chose to pursue the classification of Z-related hexachords. Which six-note chords have identical interval counts even though no transposition or inversion turns one into the other? The [five-point classification of Erickson and Jones](https://arxiv.org/abs/2412.08997) suggested looking for a single answer valid in every equal division of the octave.

At six points, 37 templates suffice. The seven-point case raised a second question. Several formulas can produce the same pair, and several pairs can belong to a larger fibre. Counting the overlaps required tracking the intersections of the domains of the gap maps. This also gave a sharp bound at eight points. The author then asked for the full eight-point catalogue.

The eight-point search produced 19,443 unordered linear graphs. Compressing them gave 1,637 templates. To show that the list was minimal, each template was tested on a pair that no other entry could produce. The remaining question was whether a different choice of formulas could do better. The finite cover lemma in Section 2 settles this for every fixed weight within the stated format.

The author chose the successive problems and proposed combining the results. OpenAI ChatGPT developed the arguments, implemented and ran the searches, and drafted the manuscript. The article gives the scope of the checks in Section 9 and the AI acknowledgment on the last page.
