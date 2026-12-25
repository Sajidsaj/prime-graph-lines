# The intercept sequence c(n)   (computer-assisted; not peer reviewed)   -- version 5

Every statement carries a tag: **[Proved]** (a proof is given or cited), **[Computed]** (an exact finite computation, reproducible with the commands in Section 7),
**[Numerical]** (observed in data, no proof), **[Heuristic]** (a model or a sketch). Nothing tagged Numerical or Heuristic is claimed as a theorem.
Version 3 (December 2026) added: Section 3.2 (scale of delta), 3.3 (zeros of zeta predict the hull offset; details and the Fourier picture in docs/ZEROS.md), 3.5-3.7, Section 4 (predictions made before any test, with a later check of their intervals), Section 5 (literature).
Version 4 (20 December 2026) adds: the rows n = 25, 26, 27 (exact counts of all lines with c >= 3142000001, 8185000001, 21354000001; c_hull(25) = 3143634039, c_hull(26) = 8186375345, c_hull(27) = 21356572033, all inside the pre-registered intervals; n = 27 was predicted in writing, hull, best-line position and a(27), before it was computed), Section 3.8 (the count profile, hence the position and height of the best line, from the zeros of zeta alone; details in docs/PROFILE.md), and the updates of Sections 3.2, 3.3, 4, 6, 7.
Version 5 (21 December 2026): a(n) and c(n) are now exhaustive over ALL integer c for n = 25, 26, 27 as well (new program src/search/exh_levels.cpp, docs/EXHAUSTIVE_LEVELS.md; it also reproduces the whole table for n <= 24 including ties), A232879(22..27) = -c_hull(n) was recomputed by two further programs and proved for n <= 27 as a computer-assisted theorem (docs/INDEPENDENT_CHECK.md, docs/PROOF_A232879.md).

## 0. Definition and values
a(n) is the maximum number of points (k, prime(k)), prime(k) <= 4*exp(n), on one line of slope n. A line of slope n through such points has the form
prime(k) = n*k - c with an integer c. **c(n)** is the smallest c for which the line attains a(n) points. Equivalently: the smallest most frequent value of
the numbers n*k - prime(k) over the primes prime(k) <= 4*exp(n) (a "mode"; a(n) is its multiplicity). Two ties occur for n <= 27 (none for n = 25, 26, 27): n = 6 (c = 71, 73) and
n = 16 (c = 638591, 638623, 638629); the smallest c is taken. c_hull(n) = max_k (n*k - prime(k)) is the intercept of the support line of the prime graph
(= -A232879(n)); delta(n) = c_hull(n) - c(n) is the vertical distance of the best line above the support line.

| n | a(n) | c(n) | c_hull(n) | delta(n) | delta/e^(n/2) |
|---|------|------|-----------|----------|---------------|
| 1 | 2 | -1 | -1 | 0 | 0.000 |
| 2 | 3 | 1 | 1 | 0 | 0.000 |
| 3 | 4 | 4 | 5 | 1 | 0.223 |
| 4 | 8 | 11 | 13 | 2 | 0.271 |
| 5 | 8 | 28 | 37 | 9 | 0.739 |
| 6 | 20 | 71 | 83 | 12 | 0.597 |
| 7 | 12 | 179 | 194 | 15 | 0.453 |
| 8 | 31 | 429 | 469 | 40 | 0.733 |
| 9 | 25 | 1061 | 1111 | 50 | 0.555 |
| 10 | 52 | 2603 | 2743 | 140 | 0.943 |
| 11 | 27 | 6497 | 6698 | 201 | 0.821 |
| 12 | 79 | 15967 | 16379 | 412 | 1.021 |
| 13 | 50 | 39825 | 40543 | 718 | 1.079 |
| 14 | 102 | 98899 | 101251 | 2352 | 2.145 |
| 15 | 93 | 253574 | 254053 | 479 | 0.265 |
| 16 | 117 | 638591 | 640483 | 1892 | 0.635 |
| 17 | 121 | 1621247 | 1622840 | 1593 | 0.324 |
| 18 | 391 | 4132129 | 4133371 | 1242 | 0.153 |
| 19 | 141 | 10566544 | 10578367 | 11823 | 0.885 |
| 20 | 558 | 27128411 | 27130829 | 2418 | 0.110 |
| 21 | 587 | 69801853 | 69814219 | 12366 | 0.341 |
| 22 | 1069 | 180191043 | 180215047 | 24004 | 0.401 |
| 23 | 503 | 466343633 | 466362424 | 18791 | 0.190 |
| 24 | 2572 | 1209439339 | 1209473911 | 34572 | 0.212 |
| 25 * | 1010 | 3143446011 | 3143634039 | 188028 | 0.701 |
| 26 * | 3368 | 8186308831 | 8186375345 | 66514 | 0.150 |
| 27 * | 2739 | 21356506643 | 21356572033 | 65390 | 0.090 |

(c(n), a(n): exhaustive search, data/results.csv; c_hull(n): hull of all primes <= 1.3e11, FINDINGS.md Section 3. *Rows 25, 26, 27 [Computed]: c_hull(n) from a sieve of the primes (n = 25: all primes <= 4.58 e^25; n = 26: all primes <= 4.58 e^26, n = 27: all primes <= 4.5 e^27 (both beyond e^(n+3/2), identical to the shorter runs to 1.1 e^n), so c_hull(26) and c_hull(27) are rigorous in the sense of FINDINGS.md Section 3 (PROFILE.md Sections 5, 6)), all checked independently with Lucy's algorithm (PROFILE.md Sections 4 - 6); a(n) and c(n) for n = 25, 26, 27 are the maximum and its smallest position over ALL integer c (docs/EXHAUSTIVE_LEVELS.md, version 5; the earlier counts over the ranges c >= 3142000001, 8185000001, 21354000001, i.e. lines within 6.1, 3.1, 3.5 e^(n/2) of the support line, gave the same values). delta(n)/(n e^(n/3)) = 1.81 (n = 25, the largest so far), 0.44 (n = 26) and 0.30 (n = 27), typical (Section 3.2).)

## 1. Proved
**Theorem 1 [Proved].** c(n) <= c_hull(n). Equality holds iff the support line carries a(n) points; for n = 1, 2 this is the case, and delta(n) > 0 for 3 <= n <= 27 [Computed].
*Proof.* Every point of the line satisfies n*k - prime(k) = c(n), so c(n) <= max_k (n*k - prime(k)). QED

**Theorem 2 [Proved].** If the best line has at least two points, then gcd(c(n), n) = 1; in particular c(n) is odd for even n, and every prime on the line is congruent to -c(n) mod n.
*Proof.* Let d = gcd(c, n). Then n*k - c is divisible by d for every k. If d > 1, every prime on the line equals d, so there is at most one point. QED
(a(n) >= 2 holds for all n <= 27; the statement is checked on the table by c_sequence_checks.py. This is Proposition 1 of FINDINGS.md.)

**Theorem 3 (the whole prime graph, no search bound) [Proved, computer-assisted; rests on T1, T3, T4 of PROOFS.md].**
(a) n = 1: the unique line with a_inf(1) = 2 points is {2, 3}, c = -1.   (b) n = 2: the unique line with 3 points is {3, 5, 7}, c = 1 (PROOFS.md T2).
(c) n = 3: a_inf(3) = 4 and the unique line with 4 points is {5, 11, 17, 23}, c = 4. *Proof:* by T3 (U_far(3, 11) = 3) every line with 4 points has first point <= 11, and by T1
all its points are <= 11 + Y(3) = 462; among the primes <= 462 exactly one intercept (c = 4) gives 4 points and none gives 5.
Hence for n <= 3 the value c(n) of the bounded definition is also the intercept of the unique maximal line of the whole graph.
(d) n = 4: a_inf(4) = 8 and the intercept c = 11 is the largest intercept of an 8-point line: c_hull(4) = 13, and a line with c = 12 or 13 has all its points below exp(5.5) = 244.7
(Rosser-Schoenfeld, n*pi(x) - x < 0 for x > e^(n+3/2)); there c = 13 has 5 points and c = 12 has none.

**Proposition 4 [Proved].** c(n) <= c_hull(n) = n*li(e^n) - e^n + O(n*e^n*exp(-c*sqrt(n))) = (1 + O(1/n)) * e^n/n (Theorem 1 with Theorem A of FINDINGS.md).

## 2. Computed
**Bound invariance [Computed].** For every n = 3..18 and every bound B*exp(n) with B = 3/2, 2, 3, 4, 6, 8, 12, the pair (a(n), c(n)) computed over ALL intercepts c
is the same as for the bound 4*exp(n) (src/structure/c_sequence_checks.py, Section 3; output in data/c_sequence_checks_output.txt). So the definition does not depend on the
value 4 in the bound, at least for 3/2 <= B <= 12 and n <= 18. (For n >= 5 this does not decide the unbounded problem: Section 6.)

## 3. Numerical observations (not proved)
**3.1 Window [Numerical].** For 12 <= n <= 27 the midpoint of the first and last point of the best line is 0.993 .. 1.019 times e^n, i.e. the line is centred where the local slope of the
prime graph (ln p) equals n. The half-width (last - first)/2 is 0.87 times (median; range 0.53 .. 1.16 for 8 <= n <= 27) the value sqrt(2*n*delta(n)*e^n) that a smooth parabola
h(p) = n*li(p) - p with the same depth delta would give. In words: c(n) fixes where the best line sits and how long it is.

**3.2 Scale of delta(n) [Numerical].** delta(n) is irregular (2352 at n = 14, 479 at n = 15); there is no formula (Section 3.8 explains the irregularity and predicts where the best line lies, but not its exact depth). Its *size*, however, follows a law. A least-squares fit of ln delta(n) against n
gives the slope alpha = 0.398 +- 0.032 (n = 8..24; 0.370 +- 0.039 for n = 10..24). The independent random model of the repository (medians of its depth, n = 10..22) gives 0.413 +- 0.010.
The two natural candidate laws predict different slopes: delta ~ K*n*e^(n/3) gives alpha = 1/3 + 1/n_mean, about 0.39; delta ~ K*e^(n/2) gives alpha = 0.5 (the measured 0.398 is about three standard errors below it).
The data prefer the first: delta/(n*e^(n/3)) has geometric mean 0.47 (range 0.15 .. 1.81) for n = 8..27 (0.45 and 0.15 .. 1.58 for n = 8..24), the model median is about 1.2. The earlier remark "delta/e^(n/2) lies between 0.11 and 2.15"
holds for n <= 24 (the lower end is 0.09 when n = 25..27 are included), but this ratio drifts downward (mean 1.04 for n = 8..14, 0.34 for n = 15..27), which is what an exponent smaller than 1/2 produces. The exponent 1/3 is the one of a(n) ~ K*e^(n/3)/phi(n)
[Numerical, HEURISTIC.md]; no derivation of delta ~ n*e^(n/3) is claimed here.

**3.3 The hull offset is predicted by the zeros of zeta [Numerical; theorem-based formula, numerical test].**
(i) For every n = 3..24, c_hull(n) is larger than n*R(e^n) - e^n (R = Riemann's function) by theta(n)*e^(n/2) with theta(n) between 0.03 and 0.82 (mean 0.47). (For real slopes s the corresponding theta(s) is negative at 6 % of the values, down to -0.42; positivity at the 22 integers is therefore not remarkable, see ZEROS.md.)
(ii) *Prediction from the zeros.* The explicit formula pi(x) = sum_m mu(m)/m [ li(x^(1/m)) - sum_rho li(x^(rho/m)) ] + (tiny terms) gives, for a prime p, n*pi(p) - p = n*S(p) + n/2 - p + (rest), where S is the sum above truncated to the first NZ zeros
(m = 1, 2, 3, 5, 6). Maximising n*S(x) - x + n/2 over a fine grid of real x near e^n, with NO fitted parameter, gives theta_pred(n). Result (src/structure/zeros_hull_prediction.py; data/zeros_hull_prediction_*.txt):

| zeros used | correlation theta_pred vs theta_actual, n = 10..24 | n = 3..24 | rms difference (n >= 12) | mean (pred - actual) | sd of (pred - actual) |
|---|---|---|---|---|---|
| 500 | 0.989 | 0.873 | 0.088 | -0.091 | 0.025 |
| 2000 | 0.995 | 0.884 | 0.050 | -0.051 | 0.016 |

(The spread of theta_actual itself has sd 0.229; the bias is negative because the zeros above the NZ-th add a positive excess to the true maximum, and it shrinks as NZ grows, as it should.)
So the irregular values c_hull(n) = -A232879(n) are, to within about 0.05*e^(n/2), determined by the first zeros of zeta: the "random-looking" part of the sequence is the Chebyshev bias / explicit-formula oscillation at the scale e^(n/2).
This does not prove that the maximum is attained where the program says; it is a numerical test of a formula that is a theorem, and the n = 25, 26 predictions of Section 4 are a genuine out-of-sample test (n = 25: passed, Section 4).
The same formula tested at non-integer slopes s (new data points, using the hull of all primes <= 1.3e11) gives correlation 0.992 (2000 zeros), and the Fourier spectrum of theta(s) over real s 10 .. 24 has a peak at each of the first eight zeros of zeta (docs/ZEROS.md, with figure).
For c(n) itself this means: c(n) = c_hull(n) - delta(n) with c_hull(n) fixed by the zeros and delta(n) of size about 0.45*n*e^(n/3) (3.2), i.e. c(n) = n*R(e^n) - e^n + O(e^(n/2)) numerically.

**3.4 Comparison with random models [Heuristic; model-dependent].** In the two random walk models of the repository (independent model; sieved model with all primes <= 23 sieved) the
depth delta/e^(n/2) has median 1.87, 2.02, 1.65, 1.22, 1.05, 1.00, 0.70 for n = 10, 12, 14, 16, 18, 20, 22. The real primes give 0.94, 1.02, 2.15, 0.64, 0.15, 0.11, 0.40.
Lower-tail probabilities P(model <= real): 0.13, 0.18, 0.66, 0.15, 0.005, 0.012, 0.21. At n = 18 none of 100 and at n = 20 none of 40 independent-model simulations is as shallow as the real value; combining the even n = 10..22 with Fisher's
method gives P = 0.0016 (independence between different n is assumed). The sieved model (n = 16, 18, 20) gives 0.18, 0.005, 0.012 (Fisher P = 0.0009). An independent replication
(seed 3, n = 12, 14, 16, 18, 400, 300, 200, 100 replicates, file ties_independent.txt) gives again P = 0.005 at n = 18 and Fisher P = 0.014 over these four n. Reading: the real best line sits closer to the support line than
random "primes" would put it, by a factor of about 0.4 in depth (3.2: 0.45 against 1.2). This points in the same direction as the rigidity test of FINDINGS.md Section 5 (variance of primes in short intervals 0.06 .. 0.13 of the independent model),
which would be the natural explanation; the size of the effect on delta(n) has not been derived. It is a suggestive observation of a model difference, nothing more (the models have a window H and no long-range structure).

**3.5 Neighbouring lines form a cluster [Numerical].** Let m_n(c) be the number of points on the line with intercept c. After removing the slow trend (running mean over 40*phi(n) admissible levels), the correlation of m_n(c) between
admissible levels 1, 2, 4, 8, 16 steps apart is about 0.5 .. 0.9 for lags up to 8 and 0.16 .. 0.63 at lag 16 (n = 10..19; data/profile_correlation_output.txt, src/structure/profile_correlation.py).
So the good lines are not isolated: the best line is the noisy top of a smooth ridge, and the runner-up lines lie within about 1.5 .. 3 n of c(n). This explains why the argmax c(n) moves irregularly (and why delta(n) is irregular) although the ridge itself moves smoothly.

**3.6 Ties [Numerical].** In the independent model the maximum is attained at more than one level in 9% (n = 12), 11% (n = 14), 16% (n = 16), 11% (n = 18) of the replicates. In the real data 2 of the 19 values n = 6..24 have a tie (n = 6, n = 16). Consistent; ties are an ordinary feature, not a sign of structure.

**3.7 Nothing special in the digits [Numerical].** 6 of the 22 values c(n), n = 3..24, are prime (n = 4, 6, 7, 9, 14, 20); about 6.0 are expected from the prime number theorem for numbers of this size.

**3.8 The whole count profile, and with it the best line, from the zeros of zeta [Numerical + Heuristic; full account in docs/PROFILE.md].**
Write h(p) = n*pi(p) - p = g_n(p) + r(p) with g_n the explicit-formula curve of 3.3 (first 2000 zeros). For n = 12..19 the remainder r(p) is Gaussian (skewness ~ 0, excess kurtosis ~ 0) with sd 0.028 .. 0.031 e^(n/2); the formula
sigma = e^(n/2) sqrt((ln(T/2 pi) + 1)/(pi T)) = 0.0297 e^(n/2) (variance of the omitted zeros, T = 2515.3) predicts it. Consequently the number of points m_n(c) of the line with intercept c is, in expectation, the occupation density of the hill g_n blurred by sigma
(a model with no prime in it). Findings: (i) real vs model profile, level by level, correlation 0.89 .. 0.96 (n = 12..19), 0.82 (n = 25), 0.83 (n = 26), 0.86 (n = 27); (ii) for every n = 10..27 the best intercept c(n) lies within 0.054 e^(n/2) of one of the three highest peaks of the model
(highest peak for 13 of 18, in particular for n = 20, 21, 22, 24, 26 and for n = 27, the one case written down in advance, PROFILE.md Section 6); (iii) a(n) = 1.09 .. 1.93 times the model's maximum (mean 1.37). So 3.5 is explained: the irregularity of c(n) and delta(n) is the choice of the winner among a few smooth peaks whose positions the zeros fix, by fine fluctuations that the model does not describe.
(iv) The over-dispersion of the real counts around the model is the effect of the zeros left out: with 10000 instead of 2000 zeros the level-by-level correlation rises from 0.82 - 0.86 to 0.90 - 0.92 (n = 25, 26, 27) and 1 - correlation is proportional to the standard deviation of the omitted zeros (PROFILE.md 3.4). (v) The Gaussian description of the remainder holds at 13 slopes n = 14..26 (PROFILE.md 1.1).
Not proved; the model is an expectation, and which of the top peaks wins is not predicted. Gaussianity of the remainder and the ergodic step are tested, not proved; the theoretical basis (central limit theorem for the omitted zeros, Rubinstein - Sarnak) needs RH and the linear independence of the zeros.

## 4. Predictions made before any test (pre-registered, 17 December 2026)
The zero-based formula of 3.3 was run for n = 25 and 26 before any hull computation reaching e^(25+1.5) existed. The predictions below are written here so that they can be tested; they are not results.

| n | n*R(e^n) - e^n | prediction c_hull(n) (2000 zeros, bias corrected) | +- (2.5 sd) | prediction with 500 zeros | +- |
|---|---|---|---|---|---|
| 25 | 3143573732 | 3143625056 | 10463 | 3143629557 | 16633 |
| 26 | 8186365857 | 8186369378 | 17251 | 8186376811 | 27423 |

(i.e. A232879(25) should be about -3143625056 and A232879(26) about -8186369378.) Test for n = 25: `gcc -O3 -o hull src/crosschecks/convex_hull.c -lm; ./hull 3.3e11` (needs the primes up to e^26.5 = 3.2e11; the program prints only rows that are rigorous; about 45 minutes on a Colab CPU;
n = 26 needs `./hull 9e11`, about 2 hours). If the true value falls outside the quoted interval the explicit-formula picture of 3.3 is wrong at some level and this section should be corrected, not the data.
*Addendum, 19 December 2026 (the predictions above are unchanged).* At non-integer slopes up to s = 23.5 the error of the NZ = 2000 prediction has sd 0.021 - 0.023 (units e^(s/2)), against 0.016 for the integer calibration, and 13 of 14 (29 of 30 on a second, overlapping set) test points fall inside the quoted +-2.5*0.016; the NZ = 500 intervals are too narrow. A more cautious reading of the NZ = 2000 interval is +-15 000 (n = 25) and +-25 000 (n = 26). Details: ZEROS.md, Section 3.
**Result for n = 25 [Computed, 20 December 2026].** c_hull(25) = **3143634039** (p = 71475605611, k = pi(p) = 2984769586; pi(p), pi(p-1) confirmed by Lucy's algorithm), so A232879(25) = -3143634039. The pre-registered value 3143625056 +- 10463 was 8983 (2.15 sd) too small: inside the interval,
as was the 500-zero value 3143629557 +- 16633. (theta(25) = 0.225 actual, 0.191 predicted.) Hence the prediction of 3.3 passed its first out-of-sample test; the miss is 2.15 sd of the integer calibration (0.016 e^(n/2)) and about 1.5 sd of the non-integer error (0.022, Addendum above), i.e. consistent with the quoted uncertainty but on the large side; one success proves nothing about the method.
The count of all lines with c >= 3142000001 gives a(25) = 1010 at c(25) = 3143446011 (Section 0, row 25; PROFILE.md Section 4): delta(25) = 188028 = 0.70 e^(n/2) = 1.81 n e^(n/3). My earlier expectation "c(25) roughly between 3143459000 and 3143610000" (delta = 0.45 n e^(n/3)) was too optimistic:
the best line is *deeper* than that range, the largest delta/(n e^(n/3)) of all (range 0.15 .. 1.81 for n = 8..25). The model of 3.8 puts the third-highest ridge peak 7190 levels from it.
**Result for n = 26 [Computed, 20 December 2026].** c_hull(26) = **8186375345** (p = 195791070353, k = 7845286373; Lucy-confirmed), so A232879(26) = -8186375345. Pre-registered 8186369378 +- 17251: off by 5967 = 0.86 sd, inside (500 zeros: 8186376811 +- 27423, off by 1466, inside).
Both out-of-sample hull predictions therefore passed, with errors 0.034 and 0.013 e^(n/2) (the earlier calibration sd is 0.016). The count of all lines with c >= 8185000001 gives a(26) = 3368 at c(26) = 8186308831 (a(26) >= 3368 of the earlier partial search is thereby confirmed for that range of c), delta(26) = 66514 = 0.44 n e^(n/3).
c(26) lies 10512 levels (0.024 e^(n/2)) from the highest peak of the model of 3.8. **Result for n = 27 [Computed, 20 December 2026; prediction written down first, data/prediction_n27.txt].** Predicted: c_hull(27) = 21356566198 +- 28447; c(27) within 0.054 e^(n/2) of one of the model peaks 21356497469, 21356310482, 21355983167; a(27) about 2400 .. 4200.
Found: c_hull(27) = **21356572033** (p = 531775155419, k = 20486360276; Lucy-confirmed), 5835 above the prediction (0.5 sd), so A232879(27) = -21356572033; a(27) = **2739** at c(27) = **21356506643** (delta(27) = 65390 = 0.090 e^(n/2) = 0.30 n e^(n/3)),
9174 levels (0.013 e^(n/2)) from the first model peak. All three statements held. Three out of three hull predictions (n = 25, 26, 27) have now passed with errors 0.034, 0.013, 0.008 e^(n/2). That is encouraging for the explicit-formula picture of 3.3, not a proof of anything about A232879.

## 5. What the literature says (as far as I could find; December 2026)
* **Lines in the prime number graph** (S. D. Kominers, R. Mrazovic, C. Pomerance, P. Sole, arXiv:2605.22752, v3, 1 June 2026) studies B(n), the largest number of points (k, p_k), k <= n, on one line. They prove a lower bound of the shape sqrt(N/R(N))/log N (with RH: N^(1/4)/(log N)^(3/2)) and, under RH, an upper bound O(N^(3/4) (log N)^(1/2)), both for *all* lines, and say the estimates look far from optimal. Our integer-slope numerics (a(n) ~ e^(n/3), i.e. about N^(1/3) with N = 4e^n/n points) lie between their two bounds; since a(n) counts only lines of slope n, a(n) <= B(N), so this is a consistency check and not a comparison of like with like. They do not define or study an "intercept of the best line".
* **The convex hull of the prime number graph** (N. McNew, 2018; Pomerance 1979, Theorem 4.1) is the origin of the support function c_hull(n) = max(n*k - p_k). McNew notes, using Zhang and Maynard, that there are infinitely many consecutive points with an integral slope (at most 246). A232879 (Phelan) tabulates c_hull(n) with a minus sign; A376187 (Reble) is a related sequence. Our Proposition 4 and the numerical 3.3 add the link to R(x) and to the zeros of zeta.
* The vertical distance of a line from the hull is a *maximum of a random-walk-like process with parabolic drift*; in the Brownian model this is the Groeneboom (1989) / Airy-process picture (sup of Airy_2(t) - t^2, Tracy-Widom GOE). Our delta(n) is the analogue for primes, but the primes' walk has the long-range rigidity of FINDINGS.md Section 5 and the oscillation of the explicit formula (3.3), so the Brownian picture is only a rough guide. The sign bias of pi(x) - li(x) is the Chebyshev bias (Rubinstein-Sarnak).
* Long admissible patterns that recur (Section 6, unbounded problem) are the setting of the Hardy-Littlewood prime k-tuples conjecture (1923); Dubner et al. (2001) found ten consecutive primes in arithmetic progression, an explicit example of such a pattern.
* **No paper on the sequence c(n) (the best-line intercept, equivalently the mode of n\*k - p_k) and no OEIS entry for it were found**, in a search covering mid-to-late December 2026 with about a dozen queries on hull / support lines / integer slopes / zeros of zeta / occupation density; this turned up only the papers and sequences named above and A373813 (line cover). The statements above are therefore believed to be new, small, and not yet peer reviewed; no claim of priority is made. At the time of writing, the OEIS page of A232879 listed 21 terms (a(1)..a(21)); the terms a(22)..a(27) = -180215047, -466362424, -1209473911, -3143634039, -8186375345, -21356572033 are established here (a(25), a(26) by exhaustive sieve to e^(n+1.5), a(27) see PROFILE.md Section 6).

## 6. What is not proved, and why
* **Values beyond n = 24.** a(25) = 1010, c(25) = 3143446011; a(26) = 3368, c(26) = 8186308831; a(27) = 2739, c(27) = 21356506643 are exact over ALL integer c (version 5; docs/EXHAUSTIVE_LEVELS.md: coarse-to-fine counting, three passes over all primes <= 4 e^n, no other level has that many points). Version 4 had these values only for the scanned ranges c >= 3142000001, 8185000001, 21354000001 (a complete count by the plain method would have needed about 18 passes for n = 25).
* **Lower bounds for c(n), i.e. an upper bound for delta(n) (for example c(n) ~ e^n/n, or delta(n) = O(e^(n/2))).** Sketch [Heuristic]: the best line is the one with most points, so one would
  compare the number of points of some line near the support line with the number of points any deep line can have. Pigeonhole on the values n*k - prime(k) gives lines near the vertex with at least about
  exp(c*sqrt(n)) (prime number theorem) or e^(n/4) (under RH) points, which is consistent with Theorem 5 of Kominers et al.; Brun-Titchmarsh in the residue class of the line gives for a deep line only the upper bound exp(n - c*sqrt(n)) (resp. e^(n/2)).
  The proven lower bounds stay below the proven upper bounds, so counting alone cannot say which line wins; the true size a(n) ~ K*e^(n/3)/phi(n) [Numerical] lies in between.
  Deciding it needs the fluctuation of pi(x) - li(x) at scale e^(n/2) together with sharper counts of points on a line.
* **Monotonicity, window law, size of delta(n), and 3.2 - 3.6.** These need the same input. c(n) < c(n+1) is verified for n <= 23 only.
* **The unbounded problem.** For n = 4 the 16 primes 13..73 of the 8-point line form an admissible pattern (it misses a residue class modulo every prime; checked for p <= 100, trivial beyond).
  Under the quantitative prime k-tuples conjecture (the argument of PROOFS.md T5) the pattern would occur again and again at larger primes; each occurrence is an 8-point line of slope 4 with
  c = 4*pi(x) - x -> -infinity. Then the whole graph has infinitely many maximal lines and no "smallest c" exists. So the restriction to prime(k) <= 4*exp(n) is part of the definition of c(n), not only of a(n).
  (For n = 3 the pattern covers all classes mod 5 and cannot recur, which is why Theorem 3(c) is unconditional.)

## 7. Reproduce
```
python3 src/structure/c_sequence_checks.py 18      # Sections 1-3 and 5-6 of the output; about 1 min; needs numpy (mpmath optional)
gcc -O2 -o random_model_depth src/structure/random_model_depth.c -lm
gcc -O2 -o random_model_sieved_depth src/structure/random_model_sieved_depth.c -lm
./random_model_depth 18 1 100 7 ; ./random_model_sieved_depth 18 23 100 11     # last column(s): depth (integer; divide by exp(n/2)), and for the first program the number of tied levels
python3 src/structure/analyze_depth.py             # reads the three files in data/random_model/ (3.4, 3.6)
python3 src/structure/profile_correlation.py       # 3.5; about 30 s for n = 10..19
python3 src/structure/zeros_hull_prediction.py 500     # 3.3 and Section 4; about 1 min with scipy (NZ = 2000: about 10 min); needs numpy, mpmath
python3 src/structure/hull_spectrum.py data/hull_vertices_1.3e11.txt 500 1.3e11 0.25   # docs/ZEROS.md: spectrum, non-integer slopes, vertex location; about 4 min
python3 src/structure/profile_theory.py 10 28      # 3.8: model peaks vs c(n); about 2 min; commands for the other PROFILE.md tests: PROFILE.md Section 7
gcc -O3 -o profile_dump src/search/profile_dump.c -lm; ./profile_dump 25 0.3 4.58 3142000000 3143634039 > n25.txt   # Section 4: exact count of all lines, n = 25; about 8 min
```
Second, independent program for c_hull(20..27) over the whole range (new code, Lucy pi anchors): docs/INDEPENDENT_CHECK.md, `gcc -O3 -march=native -o check_hull src/crosschecks/check_hull.c -lm`.
Reference outputs: data/c_sequence_checks_output.txt, data/profile_correlation_output.txt, data/zeros_hull_prediction_500.txt, data/zeros_hull_prediction_2000.txt, for ZEROS.md the four data/hull_spectrum_output_*.txt files, and for 3.8 and Section 4 data/profile_theory_output.txt, data/profile_residual_output.txt, data/compare_exact_n25_output.txt.
The depth files were produced with n = 10, 12, 14, 16, 18, 20, 22 and 300, 300, 200, 150, 100, 40, 40 replicates (independent model; seeds 7 and 5 for n = 22), n = 16, 18, 20 with 100, 100, 40 replicates (sieved model, seed 11),
and n = 12, 14, 16, 18 with 400, 300, 200, 100 replicates (ties file, seed 3).
