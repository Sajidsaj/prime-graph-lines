# Lines of integer slope in the prime number graph
[![DOI](https://zenodo.org/badge/github/1496323919.svg)](https://doi.org/10.5281/zenodo.25200020)

Code, data and proofs behind the OEIS sequence

> **a(n) = maximum number of points (k, prime(k)) with prime(k) <= 4\*exp(n) that lie on one straight line of slope n**
> (equivalently: the maximum over integers c of #{k : prime(k) = n\*k - c, prime(k) <= 4\*exp(n)}).

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|----|----|----|
| a(n) | 2 | 3 | 4 | 8 | 8 | 20 | 12 | 31 | 25 | 52 | 27 | 79 |

| n | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 |
|---|----|----|----|----|----|----|----|----|----|----|----|----|
| a(n) | 50 | 102 | 93 | 117 | 121 | 391 | 141 | 558 | 587 | 1069 | 503 | 2572 |

| n | 25 | 26 | 27 |
|---|----|----|----|
| a(n) | 1010 | 3368 | 2739 |

All 27 terms are exact: exhaustive over all integers c (n = 25, 26, 27: coarse-to-fine bucket count over all primes <= 4\*exp(n), [`docs/EXHAUSTIVE_LEVELS.md`](docs/EXHAUSTIVE_LEVELS.md)).
The best intercepts c, the first and last point of every best line and how each value was obtained are in [`data/results.csv`](data/results.csv).

Author: Sajid Khan Hussain.
Status of this work: **computer-assisted, by the author, not peer reviewed.** Everything that is proved, computed, observed or only conjectured is labelled as such (see below).

## Quick start

```bash
pip install -r requirements.txt            # numpy, sympy, mpmath
python3 primelines.py selftest             # recomputes a(1..12), the 79-point line, the A376187 cross-check, c_hull(1..12), gcd(c,n)=1     (< 2 s)
python3 tests/run_tests.py                 # 10 consistency tests, including a(1..14) from the plain PROG loop                              (about 10 s)
python3 primelines.py table 1 16           # a(n) and every best intercept for n = 1..16                                                   (about 1 s)
python3 primelines.py verify 12 15967      # the 79-point line y = 12x - 15967: count, first and last point
python3 primelines.py hull 16              # bound-free support intercept c_hull(16) = 640483 (primes up to e^17.5)
python3 primelines.py predict 24           # numerical predictions n*R(e^n) - e^n and K*e^(n/3)/phi(n) (NOT proofs)
make test                                  # compiles the C programs and also runs exhaustive searches for n = 16 and 18
```

Terms n = 20..24 need the C program (exhaustive, with an integrity check; terms n = 25..27 need the primesieve program `src/search/exh_levels.cpp`, see below):

```bash
gcc -O3 -march=native -o exhaustive src/search/exhaustive.c -lm
./exhaustive 1 $(python3 -c "import math; print(int(4*math.exp(22)))") 22
# n=22 max=1069 at c=180191043
# out-of-range=0          <- every prime <= 4*exp(22) was counted inside the counter range: no line can have been missed
```

Measured on one core of a cloud container (7 GB RAM):

| n | 16 | 18 | 20 | 22 | 24 |
|---|----|----|----|----|----|
| time | 0.2 s | 0.7 s | 3.9 s | 28.5 s | 3.5 min |
| memory | | | 0.12 GB | 0.78 GB | 5.3 GB |

Terms n = 25..27 (all intercepts, three passes, under 1 GB; build primesieve with cmake first, commands in [`docs/PROOF_A232879.md`](docs/PROOF_A232879.md) Section 6):

```bash
g++ -O3 -march=native -fopenmp -std=c++17 -Iprimesieve/include -o exh_levels src/search/exh_levels.cpp build/libprimesieve.a -lpthread
./exh_levels 25 3143634039 1010     # arguments: n, c_hull(n), claimed a(n); prints every level with at least that many points
./exh_levels 27 21356572033 2739    # about 25 min on 2 cores
```

## What is established, and how well

| Statement | Status | Where |
|---|---|---|
| a(1..24) as listed (with the bound prime(k) <= 4\*exp(n)) | **Computed**, exhaustive over all integers c; the program checks that no prime fell outside its counters (`out-of-range=0`). Reproduced by three separate implementations here (C, numpy, plain `sympy` loop), and consistent with 44+ terms of A376187 | `src/search/`, `tests/`, `src/crosschecks/`, [`docs/FAQ.md`](docs/FAQ.md) |
| a(25) = 1010, a(26) = 3368, a(27) = 2739 | **Computed**, exhaustive over all integers c and all primes <= 4\*exp(n): a three-pass bucket count (every level with at least a(n) points is listed exactly; exactly one level per n); the same program reproduces a(1..24) with all ties; earlier restricted window scans (`src/search/wide_scan.c`) found the same lines | [`docs/EXHAUSTIVE_LEVELS.md`](docs/EXHAUSTIVE_LEVELS.md), `src/search/exh_levels.cpp`, `data/exhaustive_levels/` |
| The values do not depend on the exact bound | **Computed**: same values with the bounds 1.5\*e^n and 4\*e^n (n = 8..24) and 50\*e^n (n = 8..19) | `data/evidence.txt` |
| Without any bound: a(1..4) = 2, 3, 4, 8 | **Proved, computer-assisted** (large-sieve span bound + far/near sieve relaxation) | [`docs/PROOFS.md`](docs/PROOFS.md) T1-T4 |
| Without any bound: 8 <= a(5) <= 10 | **Proved bracket**; a(5) = 10 would follow from the quantitative prime k-tuples conjecture, which is why the sequence is defined with a bound | PROOFS.md T3-T5 |
| Without any bound: a(n), n >= 6 | **Open** (equivalent to deciding whether certain exact prime constellations exist) | PROOFS.md |
| Every line with >= 2 points has gcd(c, n) = 1 and its points lie in one residue class mod n | **Proved** (elementary); this is the reason a(n) is not monotone | [`docs/FINDINGS.md`](docs/FINDINGS.md) Prop. 1 |
| c_hull(n) = max_k (n\*k - prime(k)), n = 1..27 (this is OEIS A232879 up to sign; the terms n = 22..27 and the proof that the values are exact are what this repository adds); c_hull(n) = n\*li(e^n) - e^n + O(...) | **Computed** (hull of all primes <= 1.3e11, reproduces McNew's convex-prime counts and the 21 published terms of A232879), n = 22..27 recomputed by three independent programs over all primes < 2.4e12 and **proved as a computer-assisted theorem** (published tail bound + exhaustive sieve), and **proved** asymptotics (Theorem A) | FINDINGS.md Section 3, [`docs/PROOF_A232879.md`](docs/PROOF_A232879.md), [`docs/INDEPENDENT_CHECK.md`](docs/INDEPENDENT_CHECK.md) |
| a(n) >= n/10 for all large n | Follows from the argument of **Pomerance (1979, Theorem 4.1)** (my reading of his proof); the lines he uses are lines of this sequence. Not our result | [`docs/REFERENCES.md`](docs/REFERENCES.md) |
| a(n) ~ K\*exp(n/3)/phi(n), K about 6 | **Numerical conjecture only.** Fitted on n = 8..20, then compared with n = 21..27: ratios 0.78-1.13. Not proved | FINDINGS.md Section 5 |
| Best intercept c(n) = n\*R(e^n) - e^n + O(e^(n/2)) | **Numerical observation** (n = 3..27, offset between -1.54 and +0.36 times e^(n/2), mean -0.13) | FINDINGS.md Section 4 |
| The best intercepts c(n), n = 1..27 (a companion sequence, not yet in the OEIS), the gap delta(n) = c_hull(n) - c(n), and a model of the count profile from the zeros of zeta | **Computed** values and tests; the laws and the zeta-zero model are **Numerical / Heuristic** (not theorems; the model is an expectation, tested and pre-registered for n = 25..27) | [`docs/C_SEQUENCE.md`](docs/C_SEQUENCE.md), [`docs/PROFILE.md`](docs/PROFILE.md), [`docs/ZEROS.md`](docs/ZEROS.md) |
| Why a simple random model is 10-50% too low for large n | **Tested, partly explained**: pair correlations explain 4-12%; the real primes have only about one tenth of the model's variance at the relevant scale (measured; they are far more rigid), which points in the right direction but its effect on a(n) is not derived | FINDINGS.md Section 5 |

What is **not** known: any closed formula for a(n); a proof that a(n) grows like e^(n/3); the unbounded values for n >= 5; exact values for n >= 28.
Nothing in this repository was checked by a referee. Where a result depends on a published theorem, the theorem and the place it was read are cited in `docs/REFERENCES.md`.

## Repository map

```
primelines.py            command-line tool (compute / table / verify / minprime / hull / predict / selftest)
data/results.csv         a(n), best intercept, first/last index and prime, status, for n = 1..27
data/evidence.txt        robustness checks (bound variations, A376187 cross-check, wide scans)
data/convex_hull_check.txt, structure_checks_output.txt, random_model/   raw outputs behind docs/FINDINGS.md
docs/FAQ.md              questions a reader is likely to ask, with answers
docs/PROOFS.md           what can be proved without a search bound (T1-T5) and an audit of what each result rests on
docs/FINDINGS.md         structure: Prop. 1-2, c_hull, Theorem A, numerical laws, random-model tests (every statement tagged Proved/Computed/Numerical/Heuristic)
docs/HEURISTIC.md        why the best lines sit near e^n and how long they are
docs/REFERENCES.md       papers used, with the exact theorem/page used and credit for the lines
docs/RELATED_PROBLEMS.md consecutive primes in AP and other related problems
docs/EXHAUSTIVE_LEVELS.md a(n), c(n) over ALL intercepts for n <= 27 (coarse-to-fine count; validation on n <= 24)
docs/PROOF_A232879.md    computer-assisted proof of A232879(n), n <= 27 (published tail bound + exhaustive sieve)
docs/INDEPENDENT_CHECK.md second and third independent recomputations of c_hull (own sieve, primesieve) with Lucy pi anchors
docs/C_SEQUENCE.md, PROFILE.md, ZEROS.md   the companion sequence c(n), delta(n), the zeta-zero model of the count profile (values, tests, literature)
src/search/              exhaustive.c (n <= 24), small_n.py (numpy, n <= 19), wide_scan.c (windowed scan, the earlier lower bounds for n = 25, 26); exh_levels.cpp, best_line.cpp (n = 25..27, over all c; need primesieve); profile_dump.c, window_dump.c (count profiles)
src/proofs/              span bound, far/near sieve bound, independent re-implementations, tests of the DP
src/crosschecks/         A376187 cross-check, intercept formula, convex hull program
src/structure/           numerical-law checks and random-model simulations
tests/run_tests.py       fast consistency tests
```

## Credit and related work

The lines counted here are the lines of integer slope that Pomerance used to show that the prime number graph contains arbitrarily many collinear points
(C. Pomerance, *The prime number graph*, Math. Comp. 33 (1979), 399-408, Theorem 4.1), and they are the integer-slope case of the lines in
S. D. Kominers, R. Mrazovic, C. Pomerance, P. Sole, *Lines in the prime number graph*, arXiv:2605.22752 (2026). Related OEIS entries: A373813, A376187, A376188, A376190.
The contribution of this repository is the exact computation of the maximum for each integer slope, the evidence and checks around it, and the proofs in `docs/PROOFS.md`.
Full list: [`docs/REFERENCES.md`](docs/REFERENCES.md).

## License and citation

MIT License, Copyright (c) 2026 Sajid Khan Hussain (see [`LICENSE`](LICENSE)). To cite, use [`CITATION.cff`](CITATION.cff).
