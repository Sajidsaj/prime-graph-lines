# Structure behind the sequence: what is proved, computed, observed, or only heuristic

Tags used for every statement:

* **[Proved]** - an argument is given here (elementary, or a direct consequence of a cited theorem). Not peer reviewed.
* **[Computed]** - an exact computation that anyone can rerun with the code in `src/`.
* **[Numerical]** - a pattern seen in the computed data. Not proved, and not claimed to be.
* **[Heuristic]** - a model-based explanation. Not proved.

Nothing here changes the definition or the data of the sequence; this file explains it and cross-checks it.
a(n) = max over integers c of #{k : prime(k) = n*k - c and prime(k) <= 4*exp(n)}  (../README.md).
Credit for the lines themselves: Pomerance 1979 (Theorem 4.1) and Kominers-Mrazovic-Pomerance-Sole 2026 (see REFERENCES.md).

---------------------------------------------------------------------------------------------------

## 1. A line has a single residue class, and gcd(c, n) = 1   [Proved]

**Proposition 1.** Let L: y = n*x - c with integers n >= 1 and c.
(a) Every prime p_k on L satisfies p_k = n*k - c, hence p_k = -c (mod n).
(b) If d = gcd(c, n) > 1, then L contains at most one point of the prime graph (namely (pi(d), d), and only if d itself is prime).
Consequently every line with at least two points has gcd(c, n) = 1, and its points lie in one of the phi(n) invertible residue classes mod n.

*Proof.* (a) is p_k = n*k - c. (b) d divides n and c, so d divides n*k - c = p_k; a prime divisible by d > 1 equals d; so p_k = d, and k is determined. QED

[Computed] All 27 optimal lines of the sequence (n = 1..27) have gcd(c(n), n) = 1 (see `data/results.csv` and `tests/run_tests.py`; `src/structure/structure_checks.py` prints the column for n <= 24).
Why it matters: the walk of Section 2 can only sit on a fraction phi(n)/n of the integer levels. This is the origin of the factor 1/phi(n) in Section 5.

## 2. Reformulation as a local time   [Proved, elementary]

Put W_n(k) = n*k - p_k, so W_n(k+1) - W_n(k) = n - g_k with g_k = p_{k+1} - p_k the prime gap.
a(n) is the maximum, over levels c, of the number of k with W_n(k) = c (restricted to p_k <= 4*exp(n)).
Two indices k < l are on the same level iff p_l - p_k = n*(l - k), i.e. **the average of the l - k gaps between p_k and p_l is exactly n**.
Consecutive indices on one line are consecutive primes in arithmetic progression with common difference n (CPAP, see RELATED_PROBLEMS.md).
Near p the mean gap is log p, so W_n rises while p < exp(n) and falls afterwards; its global maximum is c_hull(n) of Section 3.

## 3. The support function c_hull(n) = max_k (n*k - p_k) of the prime graph   [Computed + Proved asymptotics]

c_hull(n) is the support function of the lower convex hull of the prime graph, and every line prime(k) = n*k - c has c <= c_hull(n).
It needs no search bound: for n >= 2 the maximum is attained at a prime p <= e^(n+3/2), because Rosser-Schoenfeld (1962, Theorem 2, (3.4)) gives pi(x) < x/(log x - 3/2) for x > e^(3/2), so n*pi(x) - x < 0 for x > e^(n+3/2), while c_hull(n) >= 2n - 3 > 0.

**[Computed] Table n = 1..24** (hull of all primes <= 1.3e11, which covers e^(24+1.5) = 1.19e11; `data/convex_hull_check.txt`). The same run reproduces McNew's counts of convex primes at 10^1..10^11 exactly (3, 6, 12, 22, 36, 65, 121, 223, 413, 756, 1409).

```
n  c_hull(n)       n  c_hull(n)            n  c_hull(n)
1  -1               9  1111                17  1622840
2  1               10  2743                18  4133371
3  5               11  6698                19  10578367
4  13              12  16379               20  27130829
5  37              13  40543               21  69814219
6  83              14  101251              22  180215047
7  194             15  254053              23  466362424
8  469             16  640483              24  1209473911
```
(This run stopped at 1.3e11. Update 21 December 2026: n = 25, 26, 27 were later computed by three independent programs over all primes < 2.4e12 (> e^(27+1.5)): c_hull(25..27) = 3143634039, 8186375345, 21356572033, with p/e^n = 0.9926, 1.0003, 0.9995; see `docs/PROOF_A232879.md`, `docs/INDEPENDENT_CHECK.md`.)
The maximizing prime p* satisfies p*/e^n in [0.34, 1.10] for n <= 10 and in [0.957, 1.016] for 11 <= n <= 27.

**[Computed] Integer-slope hull edges.** For n = 1, 2, 3, 4, 11, 16, 20, 24 (and no other n <= 24) the maximum is attained at two hull vertices, i.e. the lower hull of the prime graph has an edge of slope exactly n:
n=11: primes 59753 and 59797 (k = 6041 and 6045, three primes between); n=16: consecutive primes 8787901 and 8787917 (gap 16);
n=20: 480267751 and 480267791 (k differs by 2); n=24: consecutive primes 26554262369 and 26554262393 (gap 24).
Primality, the indices pi(p) and the primes in between were re-checked independently with sympy for n = 11, 16, 20; for n = 24 primality of both primes and that they are consecutive were re-checked (pi(p) was not recomputed). By Proposition 1 these support lines have gcd(c, n) = 1. (This only gives a(n) >= 2 for these n, which is already known from the table.)

**Theorem A [Proved, uses the prime number theorem with the classical error term and a prime-gap bound p' - p << p^theta, theta < 1].**
Let h(x) = n*li(x) - x. Then
  c_hull(n) = n*li(e^n) - e^n + O(n*e^n*exp(-c*sqrt(n))),
and since n*li(e^n) - e^n = n*Ei(n) - e^n = e^n * (1/n + 2!/n^2 + 3!/n^3 + ...) as an asymptotic series, for every K
  c_hull(n) = e^n * (1/n + 2/n^2 + 6/n^3 + ... + K!/n^K) + O_K(e^n / n^(K+1)).
In particular c_hull(n) ~ e^n/n. Under RH: c_hull(n) = n*li(e^n) - e^n + O(n^2 * e^(n/2)).

*Proof.* h'(x) = n/log x - 1 and h''(x) = -n/(x log^2 x) < 0, so h is concave on x > 1 with maximum h* = h(e^n) = n*li(e^n) - e^n > 0. For a prime p = p_k, n*k - p = h(p) + n*(pi(p) - li(p)).
Upper bound: for p <= e^(n+3/2), n*k - p <= h* + n*E, where E = max_{2<=t<=e^(n+3/2)} |pi(t) - li(t)|; for larger p the value is negative. So c_hull <= h* + n*E.
Lower bound: let p be the largest prime <= e^n and D = e^n - p. Since h'(e^n) = 0, Taylor gives h(p) >= h* - (D^2/2) * max|h''| >= h* - 2*D^2/(n*e^n) (Bertrand: p > e^n/2, so log p > n - 0.7 and |h''| <= 4/(n*e^n) for n >= 3). Hence c_hull >= h* - n*E - 2*D^2/(n*e^n). By Hoheisel-Ingham (e.g. theta = 0.525, Baker-Harman-Pintz) D << e^(theta*n), so the last term is O(e^((2*theta - 1)*n)), negligible.
With E << e^(n+3/2) * exp(-c*sqrt(n)) (de la Vallee-Poussin) this gives the first formula; under RH |pi(t) - li(t)| < sqrt(t) * log t/(8*pi) for t >= 2657 gives the RH version. The series statement is the standard asymptotic expansion of Ei(n). QED

[Computed] Check of the expansion (n = 19): sum up to K = 5 is 10,580,276 against c_hull(19) = 10,578,367 (0.02%).
Theorem A is a modest statement (it is essentially the prime number theorem at second order). It is the only fully proved formula found; it says where the top of the walk W_n is.

**c_hull(n) is already in the OEIS as A232879** (John R. Phelan, Dec 2013; terms up to n = 21 by T. D. Noe): there it is the y-intercept b of the line y = n*x + b that is tangent to the curve y = prime(k) from below, so A232879(n) = -c_hull(n). The terms n = 1..21 given there are identical to the table above (checked term by term, with the sign reversed). Credit for the sequence and for those terms belongs to its authors. What this repository adds is (i) the terms n = 22, ..., 27, i.e. A232879(22..27) = -180215047, -466362424, -1209473911, -3143634039, -8186375345, -21356572033; (ii) the argument (PROOFS.md, Rosser-Schoenfeld 1962) that the maximum is attained for primes below exp(n + 3/2), so that a value is rigorous as soon as all primes up to that limit have been examined (for n = 20 and 21 this needs primes up to 2.2e9 and 5.9e9; the OEIS comment says 'verified for primes less than 2*10^9', which this criterion covers for n <= 19; the runs here cover n <= 27, see docs/PROOF_A232879.md); and (iii) Theorem A. It is therefore not proposed as a new sequence.
The list of n for which the hull has an edge of slope exactly n (1, 2, 3, 4, 11, 16, 20, 24; known only up to 24) is only an observation, too short and of unknown completeness for an OEIS entry.

## 4. Where the best line sits: c(n) = n*R(e^n) - e^n + O(e^(n/2))   [Numerical]

R is Riemann's function R(x) = sum mu(m)/m * li(x^(1/m)).
Using mpmath, `src/structure/structure_checks.py` and the table below compare the true intercept c(n) of the best line with n*R(e^n) - e^n.
Values of (c(n) - (n*R(e^n) - e^n)) / e^(n/2) for n = 3..27:

```
n=3  0.32  n=4  0.20  n=5  0.08  n=6  0.02  n=7  0.05  n=8 -0.17  n=9 -0.17  n=10 -0.29  n=11 -0.11  n=12 -0.46  n=13 -0.57  n=14 -1.54
n=15 0.36  n=16 -0.15 n=17 -0.10 n=18 -0.03 n=19 -0.18 n=20  0.30 n=21 -0.31 n=22 -0.17 n=23  0.33 n=24 -0.15 n=25 -0.48 n=26 -0.13 n=27  0.18
```
All 25 values lie in [-1.54, 0.36] (mean -0.13, standard deviation 0.38): the intercept of the best line is predicted to within about half of e^(n/2), i.e. to a relative error of about 1e-5 at n = 24. For n = 25, 26, 27 the intercepts are those of the exact best lines (`docs/EXHAUSTIVE_LEVELS.md`; the formula was not used to find them).
With li instead of R the offset is systematic: (c(n) - (n*li(e^n) - e^n))/e^(n/2) lies in [-2.9, -0.8] with mean -1.6. Part of this is li(x) - R(x), which is about li(sqrt x)/2 and contributes about -e^(n/2) after multiplication by n; the rest is the depth delta(n) of the best line below the hull (below).
[Heuristic reason] pi(x) = R(x) + (oscillating terms from the zeta zeros of size about sqrt(x)/log x), so n*pi(x) - x = n*R(x) - x + O(sqrt(x)) near x = e^n, and the best line sits just below the top of this parabola.
The hull value c_hull(n) is about 0.5*e^(n/2) above the same prediction ((c_hull - (n*R(e^n) - e^n))/e^(n/2) lies in [0.03, 0.82], mean 0.47, for n = 3..24), as expected for a maximum over many fluctuating candidates.
Use: to look for the best line for larger n one only needs intercepts c with |c - (n*R(e^n) - e^n)| <= 2*e^(n/2) (a search heuristic, not a proof).

**Depth below the support line.** [Computed] delta(n) = c_hull(n) - c(n) = 0, 0, 1, 2, 9, 12, 15, 40, 50, 140, 201, 412, 718, 2352, 479, 1892, 1593, 1242, 11823, 2418, 12366, 24004, 18791, 34572, 188028, 66514, 65390 (n = 1..27).
[Numerical] delta(n)/e^(n/2) lies between 0.09 and 0.89 for 15 <= n <= 27 (mean 0.34) and delta(n)/(n*e^(n/3)) between 0.15 and 1.81 (mean 0.55, largest at n = 25, no visible trend); the walk heuristic of Section 5 predicts a size of order n*e^(n/3). Twenty-seven data points cannot separate the two scalings.

## 5. The size of a(n): a(n) ~ K * e^(n/3) / phi(n), K about 6   [Numerical + Heuristic]

**[Numerical] Regression** (n = 5..24, `src/structure/structure_checks.py`, section "log-linear fit"): log a(n) = 1.94 + 0.323*n - 0.98*log phi(n), standard errors 0.010 (for the n-coefficient) and 0.10 (for the phi-exponent), residual sd 0.18.
So the exponent of phi(n) is -1 within one standard error and the exponent of n (0.323) is about one standard error below 1/3. Without the phi(n) term the residual sd is 0.45 and the slope 0.25. The same holds with n >= 8 and n >= 10.
K(n) = a(n)*phi(n)/e^(n/3) for n = 5..24: 6.04, 5.41, 6.98, 8.62, 7.47, 7.42, 6.90, 5.79, 7.87, 5.76, 5.01, 4.52, 6.70, 5.82, 4.51, 5.68, 6.42, 6.99, 5.18, 6.90 (geometric mean for n = 8..20: 6.19; sd of log K: 0.21).
This also explains why a(n) is not monotone (a(7) = 12 < a(6) = 20; a(23) = 503 < a(22) = 1069): slopes with many small prime factors are the good ones. For example n = 6, 12, 18, 24 all have phi(n)/n = 1/3 and give 20, 79, 391, 2572, while the primes n = 7, 13, 17, 19, 23 give 12, 50, 121, 141, 503.

**[Numerical] Hold-out test.** K fitted on n = 8..20 only, then used to predict n = 21..27:

```
n   phi  predicted  actual   actual/predicted
21  12      566       587        1.04
22  10      947      1069        1.13
23  22      601       503        0.84
24   8     2306      2572        1.12
25  20     1287      1010                0.78
26  12     2994      3368                1.12
27  18     2787      2739                0.98
```
Six of the seven are within one standard deviation (21%) of the prediction; n = 25 is 1.2 standard deviations below (n = 25, 26, 27 are exact values, see EXHAUSTIVE_LEVELS.md).

**[Heuristic] Derivation of e^(n/3) and 1/phi(n).** Near x = e^n the step n - g_k of W_n has mean n - log x and standard deviation about n (gaps are roughly exponential with mean n). Moving j steps away from the peak index (k about e^n/n) the mean step is about -j*n*e^(-n), i.e. a parabolic drift of total size n*e^(-n)*j^2/2, against a diffusive fluctuation n*sqrt(j). They balance at j = M with M^(3/2) = e^n, i.e. M = e^(2n/3). A walk with step deviation n spends about sqrt(M)/n steps per integer level, and only a fraction phi(n)/n of the levels is reachable (Proposition 1), so the visits to a reachable level number about (sqrt(M)/n)*(n/phi(n)) = e^(n/3)/phi(n) times a constant. The factor n cancels.

**[Computed + Heuristic] Random-model check** (`src/structure/random_model.c`, `src/structure/analyze_random_model.py`, raw output `data/random_model/random_model_mode1.txt`, `random_model_mode0.txt`, summary `random_model_results.txt`). Model: every integer m coprime to n in a window of +-5*n*e^(2n/3) around e^n is called "prime" independently with probability (n/phi(n))/log m; the walk n*k - m_k is built and its maximal level count is recorded (100 samples for n <= 20, 40 for n = 21..23, 25 for n = 24, 12 for n = 25, 10 for n = 26).
* The model reproduces the dependence on n and on phi(n): K_sim = mean*phi(n)/e^(n/3) is 4.3..5.8 (about 5.0), against 4.5..8.6 for the true values (average about 5.9). The true a(n) lies inside the simulated range for n = 12..23 and n = 25, but **above every simulated value at n = 24** (25 samples, simulated maximum 2245, true value 2572) and at n = 26 (10 samples, simulated maximum 2586, true value 3368).
  The mean ratio true/simulated mean is 1.10 for n = 12..19 and 1.30 for n = 20..26 (no simulation was run for n = 27): the model captures the exponent and the phi(n) dependence but **underestimates the constant by 20-50% for large n**.
  A wider window (+-12 instead of +-5 times n*e^(2n/3); n = 22: 40 samples, mean 675 against 742; n = 24: 12 samples, mean 1745 against 1710; files `data/random_model/random_model_hf12_n22.txt`, `random_model_hf12_n24.txt`) gave no higher values, so truncation of the window is not the cause.
* **[Computed] Test 1 of the missing ingredient: pair correlations (Hardy-Littlewood 1923, Section 5.3, Conjecture B).** The number of prime pairs p, p+d carries the extra factor of the product over odd primes q | d of (q-1)/(q-2), and two points of a line of slope n are at a distance divisible by n.
  `src/structure/random_model_sieved.c` builds this in: "primes" are the integers coprime to every prime q in S = {q <= z} u {q | n}, each chosen independently with probability C/log m, C = prod over q in S of (1-1/q)^(-1) (density 1/log m as before; pair correlations carry the Hardy-Littlewood factor for the primes in S). z = 1 is the model above. Results (`data/random_model/sieved_sweep.txt`, `sieved_sweep_summary.txt`; 100 samples for n = 18, 20; 40, 30, 20-22 for n = 21, 22, 24):
```
n    z=1: mean  true/mean     z=13: mean  true/mean     z=23: mean  true/mean     mean(z=23)/mean(z=1)
18      338.2     1.16          344.6      1.13           356.9      1.10           +5.5%
20      482.0     1.16          496.6      1.12           502.1      1.11           +4.2%
21      431.6     1.36          436.5      1.34           482.6      1.22          +11.8%
22      718.8     1.49          791.1      1.35           772.7      1.38           +7.5%
24     1687.8     1.52         1927.9      1.33          1826.3      1.41           +8.2%
```
  **Result: the pair-correlation factor raises the model by only 4-12% and explains only a small part of the 10-50% gap.** (Primes q > 23 are not included; each contributes a factor below 1.05 and the factors average to 1 over d, so I do not expect them to change this, but I did not test it.) At z = 23 the computed values are above the simulated mean by 0.5 to 2.1 standard deviations of a single sample (n = 18, 20: 0.5; n = 21: 1.0; n = 22: 1.7; n = 24: 2.1), so no single n is strong evidence; what is notable is that all of n = 18..24 (and n = 25, 26, whose values are now exact) lie on the same side.
* **[Computed] Test 2 of the missing ingredient: long-range rigidity of the primes** (`src/structure/short_interval_variance.c`, output `data/random_model/short_interval_variance.txt`, all primes <= 5.0e9 sieved, about 25 s). An independent model has Var(pi(x+h) - pi(x)) = h/log x for every h. For the real primes near x = e^n, with h = n*e^(2n/3) (the span scale of the best lines, see HEURISTIC.md) and residual r = pi(x+h) - pi(x) - (li(x+h) - li(x)), the measured ratio Var(r)/(h/log x) is
```
n      16     17     18     19     20     21     22
ratio  0.061  0.064  0.089  0.110  0.100  0.130  0.122
```
  (about 40 to 220 overlapping windows each, so each entry is uncertain by perhaps 20-30%; for small h the ratio is about 0.5-0.6 at h = 1000 and decreases steadily as h grows, see the file). The real primes therefore have only about one tenth of the variance of the independent model at exactly the scale that decides the lines (they are far more rigid). This is the behaviour predicted by Goldston-Montgomery (under RH and the pair-correlation conjecture Var(pi(x+h) - pi(x)) is about (h/log x)*(log(x/h)/log x), i.e. a fraction 1 - log h/log x of the Poisson value h/log x: 0.16-0.19 here; D. A. Goldston, H. L. Montgomery, "On pair correlations of zeros and primes in short intervals", in Analytic Number Theory and Diophantine Problems, Progress in Math. 70, Birkhauser 1987, 183-203, as stated in Montgomery-Soundararajan, "Beyond pair correlation", arXiv:math/0003234); the measured ratio follows the shape of that prediction but lies below its leading term by a factor 0.4-0.7.
  **Interpretation [Heuristic, not tested further].** The independent model is wrong by a large factor in the variance at the relevant scale, and it is wrong in the direction that gives too few visits to a level (a stiffer walk stays closer to the parabola and revisits levels more often). So rigidity is a qualitatively correct explanation for "true a(n) > model" and a much larger effect than pair correlations. A one-scale estimate (variance reduced by a factor rho at the scale M gives a factor rho^(-1/3) in the number of visits) would give about 2, more than the observed 1.1-1.5, because the suppression is only present at long scales (the ratio is about 0.5 at short scales); I did not build a model that has the correct variance at all scales, so the size of the effect is **not** established. The honest summary is: the simple random model captures the exponent e^(n/3) and the factor 1/phi(n); the remaining constant is off by 10-50% and the reason is long-range rigidity of the primes, whose exact effect on a(n) is not derived here.
* The same model **without** the arithmetic factor (plain independent "primes" with probability 1/log m, mode 0) fails for every n with small phi(n)/n: for n = 12, 14, 15, 16, 18, 20, 21, 22 the true a(n) is above all 30 simulated values, whereas for n = 13, 17, 19 (n prime, phi(n)/n close to 1) it agrees. So the strong dependence of a(n) on the factorisation of n is a genuine arithmetic effect, and it is exactly the effect of Proposition 1.
This is evidence for the heuristic, not a proof.

**Not tested (only the model).** The formula would predict a(28), a(29) and a(30) of about 5.8e3, 3.5e3 and 1.7e4 (K = 6.19 fitted on n = 8..20; a factor of about 1.25 either way, which is the scatter seen in the hold-out test). These values were not computed; `src/structure/structure_checks.py` prints them. (a(27) was predicted as about 2.8e3 in the same way and is 2739.)

## 6. Comparison with what is proved   [Proved in the cited papers; my reading]

* Unconditionally a(n) >= n/10 for all large n (Pomerance 1979, Theorem 4.1; the lines used are exactly those of this sequence). Nothing better is known unconditionally, to my knowledge.
* Under RH the KMPS method gives a(n) >> e^(n/4)/n^(3/2) (my reading of their Theorem 5 argument; the paper states it for B(N)).
* The data and the model suggest a(n) is about 6*e^(n/3)/phi(n), between those and the RH upper bound of order e^(3n/4) (my reading of their Theorem 6 argument).
* Without the bound 4*exp(n) the sequence is finite for every n (PROOFS.md T1), but its terms for n >= 5 are not determined by this work (PROOFS.md, status table).

## 7. What was NOT found

* No closed formula or recurrence for a(n), and no reason to expect one: a(n) is a maximum of a local time of the walk W_n.
* No proof of the e^(n/3) growth; the best unconditional lower bound is linear in n.
* No exact value beyond n = 27 (a(25) = 1010, a(26) = 3368, a(27) = 2739 are exact since 21 December 2026, EXHAUSTIVE_LEVELS.md), and no whole-graph value for n >= 5 (a(5) is only bracketed in 8..10).
* No unconditional upper bound better than the trivial ones for the bounded definition.
Theorem A, the support-function table, the integer-slope hull edges, and the numerical laws of Sections 4-5 are the only structural results from this work; only Theorem A and Propositions 1-2 are proofs.

## 8. Reproduce

```
python3 src/structure/structure_checks.py              # gcd check, Theorem A numerics, intercept law, K(n), hold-out test (needs mpmath, sympy, numpy); output = data/structure_checks_output.txt
gcc -O3 -o hull src/crosschecks/convex_hull.c -lm; ./hull 2e9       # 18 s: c_hull(n) rigorous for n <= 19, McNew counts up to 10^9
./hull 1.3e11                                           # about 17 min (5.3e9 primes): c_hull(n) rigorous for n <= 24, McNew counts up to 10^11
gcc -O3 -march=native -o random_model src/structure/random_model.c -lm
./random_model 20 1 100 7                              # n mode reps seed; mode 1 = with arithmetic factor, mode 0 = plain
python3 src/structure/analyze_random_model.py data/random_model/random_model_mode1.txt data/random_model/random_model_mode0.txt
bash src/structure/run_sieved_sweep.sh > sieved.txt; python3 src/structure/analyze_sieved.py sieved.txt   # Test 1 (about an hour)
gcc -O3 -march=native -o siv src/structure/short_interval_variance.c -lm; ./siv 22                       # Test 2 (about 25 s, 0.5 GB)
```
