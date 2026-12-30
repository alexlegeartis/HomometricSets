# Verification and worked examples

Run the commands below from the directory containing the Makefile. In the Git repository this is `verification/`. In the arXiv source distribution it is `anc/`. The same code and data cover all three weights.

## Guide to the proof

| Article | Calculation | Sources |
| --- | --- | --- |
| Theorem A and Appendix A | Evaluate the distribution of fibre sizes | `homometry.py`, `countsK.json` |
| Theorems B and C | Check the compressed templates, private edges and changes of basis on the line | `verify.py`, `witnesses.py`, `witnesses.cpp`, `audit.py` |
| Theorems D and E, Appendix B | Enumerate block factorizations and reconstruct each exceptional fibre | `blocks.py`, `audit.py` |
| Section 6 | Enumerate gap matches and solve the systems of linear comparisons | `patterns.py`, `search.cpp` |
| Section 7 | Reduce the gap graphs, extract coordinates and certify coverage | `extract.cpp`, `convert.py`, `coordinates.py`, `compress.py` |
| Section 8 | Compute positive intersections, inversion weights and exact generating series | `cones.py`, `lattice.py`, `index.cpp`, `series.py` |
| Section 9 | Check oriented arcs, actual edges and direct counts at fixed orders | `alternative6.cpp`, `alternative7.cpp`, `edges.py`, `brute.cpp`, `direct6.cpp` |

A bracelet is a subset of a cyclic group considered up to translation and inversion. A fibre consists of all bracelets with one multiset of pairwise cyclic distances, including repetitions. The counts in the paper count whole fibres. Each fibre of size m gives m(m−1)/2 unordered pairs.

## Try the results

Run from the extracted directory with Python 3.10 or later. These examples use only the standard library.

```sh
python3 homometry.py counts 8 12 24 36 48 71 240
python3 homometry.py counts 6 31 --all
python3 homometry.py fibre 31 0 1 3 8 12 18
python3 homometry.py fibre 36 0 1 3 6 12 15 19 27
python3 homometry.py list 7 36 8
python3 homometry.py record 8 17
python3 homometry.py record 8 17 71 -17 -16 0
```

- `counts k n ...` evaluates Appendix A in exact rational arithmetic. Each line gives k, n and a dictionary mapping each possible multiplicity to its count. The option `--all` includes singletons by Burnside's lemma.
- `fibre n pitches...` reconstructs every bracelet from the interval multiset of the given set by a separate backtracking algorithm. It anchors a shortest interval at 0 and checks the remaining interval budget. The two examples give five and twelve realizations.
- `list k n [m]` enumerates the nontrivial fibres at a modest order by the gap graphs. If m is supplied it prints every fibre of that size. The example gives the unique size-eight class at order 36.
- `record k id [n x1 ... xr t]` evaluates a catalogue entry. Without the bracketed arguments it prints a private witness. Always supply t last, including 0 for d = 1. IDs start at 1 for each weight.

## Reproduce the computation

On Linux use GNU Make, GNU C++17 with OpenMP, 128-bit integer support and the undefined-behaviour sanitizer runtime, plus Python 3.10 or later. The reference environment used GCC 14.2 and CPython 3.12. Keep assertions enabled. Use a 64-bit machine with several GB of available RAM. Files generated during the proof go under `build/`. Run the following in sequence from the directory containing the Makefile.

```sh
make THREADS=4 quick
make THREADS=4 regenerate
make THREADS=4 all
```

The first command assumes completeness of the stored graphs and uses the given counting polynomials. The other two together reconstruct the full proof calculation. Each stage compares its output to the supplied data. Later stages may read the checked reference copy directly. The weight-eight search is the most expensive stage. Reduce THREADS on smaller machines. The Makefile serializes targets and uses OpenMP within the executables.

| Target | Calculation |
| --- | --- |
| quick | Check formal differences, generation, every substitution and private witness. Audit the line coordinates, extremal constructions, primitive exceptions, and the saved direct counts. |
| regenerate | Enumerate common positions, solve the gap comparisons and compare all 15 raw files. |
| cached | Reduce the raw files to the lists of linear graphs and compare both sides of each graph. |
| compress | Derive the point coordinates, collect equivalent templates and generate private witnesses. |
| counts | Close under intersections and symmetry cuts, determine multiplicities, invert the incidence sums and certify every rational series identity. |
| exceptions | Regenerate the primitive exceptions from the small gap graphs. |
| check | Run quick and enumerate the actual graph edges up to and including order 48. |
| direct | Recount bracelets directly through 64 and at 71, through 100 for weight six, and through 42 for the separate weight-nine test. |
| all | Run cached, compress, counts, exceptions, check and direct. |

Additional tests are available.

```sh
make THREADS=4 alternative
make THREADS=4 plain
```

The alternative search constructs oriented arcs for weights six and seven independently of the common-gap recursion. It shares the downstream graph reduction. The plain calculation rebuilds the intersection data without the projective index modulo seven. No all-orders classification for weight nine is claimed.

## Data layout

Substitute 6, 7 or 8 for K in the filenames.

- `templatesK.json` contains records with id, free rank r, torsion order d, and lists A and B. A row is the coefficient vector of the r variables followed by the coefficient of t. Free variables are arbitrary residues. The order of t must equal d. Discard collisions and congruent outputs. Duplicate pairs are taken only once.
- `witnessesK.txt` gives one line per record in the order id, n, the r variables and t. The pair from this line occurs in no other record of the same weight.
- `pairsK.json` stores pairs [X,Y] of aligned matrices of gap rays. Each matrix has K columns. The ordering is shared with `mapK.json`, whose rows give the template ID, the unit u and the prefix-index pairs of Section 7. Prefix indices start at zero.
- `countsK.json` is indexed by multiplicity and divisor, with rational coefficients in ascending degree. For each divisor of n add the indicated polynomial evaluated at n. Omitted entries are zero.
- `exceptionsK.json` lists [multiplicity, primitive order, representative]. The block seeds are regenerated by `blocks.py`.
- `reference/rawK-c.gz` gives the outputs for c common gaps, one cell per line. Each successive block of 2K integers is a pair of rows of the two gap matrices. Make expands these text tables into `build/reference/` automatically with Python. The files `reference/searchK.txt` give summary statistics.
- `reference/flatsK.json` records [source rays, multiplicity, pointwise stabilizer size, inversion weights] as in Section 8.
- `direct.txt` has rows giving k, n, the number of bracelets and fields m=count. In `direct6.txt` each row gives n, the number of bracelets and the counts for sizes one through five.

## Consistency of the printed tables

Run `python3 check_tables.py` to regenerate all thirteen LaTeX table files in a temporary directory and compare their digests with `table-sha256.txt`. In a repository checkout the test also compares the actual modular sources. The wrapper `sh check.sh` runs this check after `make quick`. A full rebuild of the mathematical computation additionally requires `make regenerate` and `make all`.

To check the data for accidental changes, run `sha256sum -c SHA256SUMS` from this directory. The supplied checksums cover all verification inputs, programs and documentation.
