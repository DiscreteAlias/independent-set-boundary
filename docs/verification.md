# Verification and reproduction

[Main results](../README.md) · [Paper](Independent-Set-Boundary.pdf) · [LaTeX](Independent-Set-Boundary.tex) · [Checksums](../SHA256SUMS)

The repository includes the exact numerical work used in Sections 3, 4, 6 and 7 of the manuscript. Appendix A describes the arithmetic. The reference run used Python 3.12.16 and SymPy 1.14.0 with assertions enabled.

## Reproduce the results

Run from the repository root with Python 3.10 or later. No data download is needed. The first command uses only the Python standard library.

```sh
python3 -B replay.py --standard-only
```

For the full replay use the pinned version of SymPy.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B replay.py
```

Equivalently, run `make check` and `make replay PYTHON=.venv/bin/python`. Run `make coverage` in a Git checkout to compare the tracked files with the manifest. The [manual workflow](../.github/workflows/verify.yml) runs the coverage check and full replay on Linux.

The runner checks the manifest before and after execution. It copies the programs to a temporary directory and compares the regenerated files with the saved ones byte for byte. The standard run reproduces seven files, and the full run reproduces all nine. A different SymPy version can change how expressions are printed. Running the checkers individually writes directly to `data/`. Use the runner to preserve the supplied files.

## What each calculation establishes

| Sections | Source | Saved output |
|---|---|---|
| 3–4 | [cubic.py](../certificates/cubic.py) | [Cubic bounds](../data/cubic.txt), [finite endpoints](../data/cubic.csv), [forward differences](../data/differences.csv), [positive polynomials](../data/polynomials.csv) |
| 6 | [expansion.py](../certificates/expansion.py) | [Series and coefficients in the transformed variable](../data/expansion.txt) |
| 6 | [original.py](../certificates/original.py) | [Second derivation in the original variable](../data/original.txt) |
| 7 | [two.py](../certificates/two.py) | [Degree-two endpoints](../data/two.csv), [shifted polynomial coefficients](../data/two.txt) |
| 4, 6, 7 | [crosscheck.py](../certificates/crosscheck.py) | [Cross-checks, Figure 1 and period tests](../data/crosscheck.txt) |

**Cubic comparison.** Positive gaps favor the deficient graph. In `cubic.csv` the upper bound at the claimed order applies to a particular construction. The lower bound at the next order holds for every graph pair. An upper bound need not be the actual minimum.

For $4\le k\le124$ the checker constructs 121 rows of forward differences, with the order increasing in steps of six. Of the 7,865 entries, 7,623 are positive and 242 are zero. Every initial entry is positive. The Newton expansion in Section 4 proves exclusion at every later admissible order.

For $k\ge125$ six bivariate polynomials certify two signs. Each of the three exclusion polynomials has 167 nonzero coefficients. Each of the three attainment polynomials has 299. All 1,398 are positive. The last exponent column records the second variable after the substitution specified for that case. The cross-check evaluates the original linear forms backwards on a determining grid of 1,950 entries in total.

**Fixed degree.** The two symbolic programs recover $a,b,c,e$ with $d$ indeterminate. In particular, they check the sign of $e$ by expanding its numerator in powers of $d-2$. The additional period calculation through $d=10,000$ is a finite test of the arithmetic formula proved in Section 6.

**Degree two.** The finite checks cover the proposed last order and the next admissible order for each $4\le k\le39$. The two rational inequalities for the tail reduce to positive polynomial coefficients. The pair and triple cases are proved in Section 2.

Use arbitrary-precision integers to read the CSV files. Opening them as numeric data in a spreadsheet can lose digits.

## Rebuild the manuscript

The [source](Independent-Set-Boundary.tex) contains all tables, the figure and the bibliography. Use pdfLaTeX with the AMS packages, Latin Modern, TikZ, caption, microtype, mathtools, geometry, graphicx, booktabs, xcolor, fancyhdr, needspace and hyperref. From the repository root run

```sh
make paper
```

Three passes resolve cross-references. The rebuilt PDF goes to `build/Independent-Set-Boundary.pdf`. The manifest covers the distributed PDF under `docs/`. PDF metadata and font output can vary across TeX installations.

## Scope

The manuscript proves the graph estimates, coverage of all admissible orders and uniformity of the analytic errors. The programs verify the finite arithmetic and symbolic identities on which those arguments rely. No Lean export or formal proof of these results is included.
