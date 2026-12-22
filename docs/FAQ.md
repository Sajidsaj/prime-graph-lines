# Questions a reader is likely to ask

Short answers with pointers; the details are in the files named. Nothing here has been refereed.

### 1. What exactly is a(n)?
a(n) = max over integers c of #{k >= 1 : prime(k) = n\*k - c and prime(k) <= 4\*exp(n)}. A line of slope n through the points (k, prime(k)) has the equation y = n\*x - c, so a(n) is the largest number of points of the prime number graph on a line of slope n, among points with prime(k) <= 4\*exp(n). Example: a(4) = 8, the points (6,13), (7,17), (10,29), (12,37), (13,41), (16,53), (18,61), (21,73) on y = 4x - 11.

### 2. Why the bound 4\*exp(n)?
* The bound is part of the definition, not a numerical accident. In the PROG line, `int(4*exp(n))` is the bound.
* **Why a bound at all.** Over the whole prime graph the maximum is finite for every n (span < e^(2n), Montgomery-Vaughan 1973; `docs/PROOFS.md` T1), but its value for n >= 5 is not known: a(1..4) = 2, 3, 4, 8 are proved without a bound, a(5) lies in 8..10, and under the quantitative Hardy-Littlewood prime k-tuples conjecture a(5) = 10, attained by an exact pattern of 37 consecutive primes at astronomically large x (`docs/PROOFS.md` T5). So the unbounded sequence cannot be computed beyond n = 4, and the bounded one can.
* **Why 4\*exp(n) in particular.** Lines of slope n are tangent to the curve li(x) at x = e^n (this is the construction of Pomerance 1979, Theorem 4.1: his lines use primes in [e^n, 2\*e^n]), so the good lines live near e^n. The factor 4 is a generous margin: all primes of the best lines found lie in [0.54, 1.36]\*e^n for n = 8..26 and within 2% of e^n for n >= 20 (`data/results.csv`: first_prime, last_prime), and the bound exceeds the span of the best line by a factor 5 to 14 for n <= 14 and 41 to 540 for n >= 15 (`docs/HEURISTIC.md`).
* **The values are not sensitive to it.** The same maxima and the same intercepts come out with the bounds 1.5\*e^n and 4\*e^n for n = 8..24, and with 50\*e^n for n = 8..19 (`data/evidence.txt`).

### 3. Is the bounded a(n) equal to the true maximum over the whole prime graph?
For n <= 4: yes, proved (computer-assisted, `docs/PROOFS.md`). For n = 5: the whole-graph value is between 8 and 10, the bounded value is 8. For n >= 6: not known; heuristically (Section 4-5 of `docs/FINDINGS.md`, `docs/HEURISTIC.md`) a better line beyond the bound is very unlikely for larger n, but that is not a proof. The entry says this explicitly: the bound is part of the definition.

### 4. How do I know the terms are correct?
* a(1..24) (and a(25..27), by the bucket count of `src/search/exh_levels.cpp`) come from an exhaustive count: for every prime p = prime(k) <= 4\*exp(n) the counter of c = n\*k - p is incremented, and a(n) is the largest counter (`src/search/exhaustive.c`). The program prints `out-of-range=0`, which certifies that no prime fell outside the counter range, so every c was counted.
* The same values come out of a separate numpy implementation (`primelines.py`, `src/search/small_n.py`) and of the plain Python/sympy loop in the PROG field of the entry (`tests/run_tests.py` compares a(1..14)).
* Cross-check with A376187 (smallest largest prime of m collinear prime-graph points): for m = 2..45 every listed value is reproduced exactly by an integer-slope line, and the best lines for n = 1,2,3,4,6,7,8 have the same largest primes as A376187(2,3,4,8,20,12,31) (`src/crosschecks/`, `data/evidence.txt`). The extended entries of that page (every listed m up to 79) are reproduced as well.
* Every best line can be recounted in one command: `python3 primelines.py verify 12 15967` (79 points, first (12125,129533), last (17484,193841)).
* Re-run times: n = 20 takes 4 s, n = 22 about half a minute (README).

### 5. How were a(25), a(26), a(27) obtained, and why is the list not longer?
n = 25, 26, 27 were computed exhaustively over all integers c with a three-pass bucket count (`src/search/exh_levels.cpp`, [`docs/EXHAUSTIVE_LEVELS.md`](EXHAUSTIVE_LEVELS.md)): pass 1 counts the load of every bucket of 256 consecutive values of c = n\*k - prime(k) over all primes <= 4\*exp(n) (2.9e11, 7.8e11, 2.1e12), pass 2 refines the heavy buckets to width 16, pass 3 counts single values exactly. A level with at least a(n) points must lie in a heavy bucket at each stage, so the final list contains every such level; for n = 25, 26, 27 it contains exactly one (1010, 3368, 2739 points). The same program reproduces the whole table n = 1..24 including ties. Earlier versions of this repository gave a(25), a(26) only as lower bounds from window scans (`src/search/wide_scan.c`, primes in [0.4, 2.5]\*e^25 etc.); the exhaustive count found the same lines. Time on 2 cores: about 2, 6 and 17 minutes (plus prime counting). n = 28 would need all primes up to 5.8e12 and is not done.

### 6. Is the idea new? What is credited to whom?
The lines are those of Pomerance (1979, Theorem 4.1: the prime graph contains k collinear points for every k; the lines are the lines of integer slope k near e^k; his pigeonhole argument gives a(n) >= n/10 for large n, in my reading of the proof) and of Kominers-Mrazovic-Pomerance-Sole (arXiv:2605.22752, 2026; bounds under RH). The OEIS entries A373813, A376187, A376188, A376190 are related but are different sequences (line covers, and the smallest largest prime with m collinear points). What this repository adds is the exact maximum for each integer slope n <= 24, with the data, and the proofs/evidence in `docs/`. Details: `docs/REFERENCES.md`.

### 7. Why integer slopes only?
The slope n and the count are then determined by one integer, the lines are exactly those of Pomerance's construction, and the count has a clean local-time description (`docs/FINDINGS.md` Section 2). Lines of rational slope (as in KMPS) are a larger family and are not covered.

### 8. Why is the sequence not monotone (a(7) = 12 < a(6) = 20, a(23) = 503 < a(22) = 1069)?
All points of a line of slope n lie in one residue class mod n, and a line with gcd(c, n) > 1 has at most one point (`docs/FINDINGS.md`, Proposition 1, proved). So only phi(n) of the n residue classes are available, and the numerical law is a(n) ~ K e^(n/3)/phi(n). Slopes with many small prime factors (6, 12, 18, 24: phi(n)/n = 1/3) are the good ones.

### 9. Is the growth formula a theorem?
No. It is a **numerical** conjecture: log a(n) = 1.94 + 0.323 n - 0.98 log phi(n) fitted on n = 5..24 (residual sd 0.18); K fitted on n = 8..20 predicted n = 21..27 within ratios 0.78 to 1.13 (n = 25, 26, 27 are exact). A heuristic derivation of e^(n/3) and 1/phi(n) is in `docs/FINDINGS.md` Section 5. The best proved lower bound I know is the one that follows from Pomerance's argument, a(n) >= n/10 for large n (my reading); under RH KMPS give much more. Nothing proves the growth rate.

### 10. A simple random model underestimates a(n) for large n. Did you look into it?
Yes (`docs/FINDINGS.md` Section 5). The model captures the exponent and the factor 1/phi(n) but is 10-50% too low for n >= 20. Two candidate causes were tested: (1) the Hardy-Littlewood pair correlations (Conjecture B) explain only 4-12% of the gap; (2) the real primes have only about one tenth of the variance of the independent model at the scale n\*e^(2n/3) (measured variance ratio 0.06-0.13, in line with Goldston-Montgomery), which goes in the right direction, but a model with the correct variance at all scales was not built, so the size of this effect is not established.

### 11. What is c_hull(n), and is it a second sequence?
c_hull(n) = max_k (n\*k - prime(k)) is the intercept of the lowest line of slope n that touches the prime graph from below. It needs no bound. It is **not** new: it is OEIS A232879 (J. R. Phelan 2013, extended to n = 21 by T. D. Noe), up to sign (A232879(n) = -c_hull(n)); our values agree with all 21 published terms. This repository extends the values to n = 27 (rigorous: published tail bound plus exhaustive sieve, three independent programs, see `docs/PROOF_A232879.md` and `docs/FINDINGS.md` Section 3) and proves an asymptotic formula (Theorem A). It plays no role in the definition or the values of a(n).

### 12. Is this peer reviewed?
No. The data are computed and reproducible; the proofs in `docs/PROOFS.md` are the author's own computer-assisted arguments built on published theorems (cited with the place they were read). They have not been refereed. `docs/PROOFS.md` ends with an audit listing exactly what each result rests on.

### 13. How do I check the most in the least time?
1. `python3 primelines.py selftest` (a(1..12), the 79-point line, A376187 cross-check, gcd property, c_hull(1..12)); 2. `python3 tests/run_tests.py`; 3. `make test` (adds exhaustive C searches for n = 16, 18 with the `out-of-range=0` certificate); 4. for the largest exact terms, `src/search/exhaustive.c` with n = 20 or 22 (4 s / 30 s).

### 14. Why is the PROG so slow for n > 14?
It is meant to be a short, readable definition (sympy, one pass over the primes). It gives a(1..14) in about 7 seconds; for larger n use `src/search/exhaustive.c` (C, segmented sieve, 2-byte counters).
