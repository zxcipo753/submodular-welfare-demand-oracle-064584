# A 0.64584-Approximation for Monotone Submodular Welfare Maximization with Demand Oracles

Qian Peng and Peiwei Wu · December 28, 2026

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Integer verifier](verify.py)

## Results

Theorem 1 rounds any feasible configuration solution for nonnegative monotone submodular valuations to a feasible allocation with expected welfare at least 0.64585 times its fractional value. The rule draws a primary configuration for each bidder. One group draws three backups, and the other can receive goods through a reserve lottery.

Theorem 2 gives a randomized polynomial-time algorithm using only demand queries at nonnegative rational prices. For rational valuations with a known polynomial bit bound, its expected welfare is at least 0.64584 times the configuration LP optimum. This improves the 0.64443 guarantee of [Wu and Liu, Theorem 1.1](https://arxiv.org/abs/2612.30915) by 0.00141. The explicit price iteration proves polynomial complexity and has a large round bound at the stated precision.

## Reproduce the certificate

From the release directory, run the following command with Python 3.8 or later. The verifier uses only the standard library and requires assertions.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

A successful run exits with status zero and ends with

```text
Closed all boxes. Visited 1115107 including internal nodes.
Certified rounding target 0.64585 and demand target 0.64584.
```

Section 8 explains the directed integer bounds for inequality (11) and the subdivision of the continuous domain. The verifier also checks the short-prefix estimate, the scalar allowance for demand implementation, the grid example at 32 bidders, and the limiting scores in Appendix A. The probability comparisons, the reduction to prefixes, and the oracle algorithm are analytic parts of the proof.

The verifier is self-contained. The proof's equation numbers (1)–(12) are preserved in the preprint, and the two examples appear in Section 1 and Appendix A. No external inputs are required.

## Integrity and build

Check the distributed files before rebuilding. A fresh PDF can have a different checksum because of build metadata.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

Build the preprint with [Tectonic](https://tectonic-typesetting.github.io/). The bibliography is included in the source.

```sh
tectonic main.tex
```

## Citation and correspondence

Qian Peng and Peiwei Wu. *A 0.64584-Approximation for Monotone Submodular Welfare Maximization with Demand Oracles*. Preprint, December 28, 2026. For the companion software, use [CITATION.cff](CITATION.cff).

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

## Lean 4 Companion Archive (`v1.0.1`)

`submodular-welfare-064584-lean4-v101.tar.gz` provides a partial Stage-1 Lean 4 formalization archive covering 188 verified structural root theorems (zero `sorry`, standard axioms only); the complete analytic proof remains in `main.tex` / `main.pdf`.
