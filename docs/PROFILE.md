# Where the best line sits: a model of the count profile built from the zeros of zeta alone   (computer-assisted; heuristic; not peer reviewed)

Tags as in C_SEQUENCE.md: **[Computed]** exact finite computation, **[Numerical]** observed in data, **[Heuristic]** a model, **[Proved]** a proof.
Nothing in this file is a theorem about a(n) or c(n). What is new here is a *model* that, using no primes at all, reproduces the counting profile of the prime graph and therefore the
position (to about 0.03 e^(n/2)) and the height (to about 20 %) of the best line, and three predictions made in advance (c_hull(25), c_hull(26), c_hull(27); for n = 27 also the position and size of the best line) that were checked by exact computations.

## 0. Summary
* For a prime p = p_k put h(p) = n*k - p = n*pi(p) - p. A line of slope n with intercept c carries m_n(c) = #{p <= 4 e^n : h(p) = c} points, so a(n) = max_c m_n(c) and c(n) is the smallest maximiser, c_hull(n) = max_p h(p).
* [Numerical] h(p) = g_n(p) + r(p), where g_n is a *smooth function built from the first 2000 zeros of zeta* and the remainder r(p) is, for n = 12..19, Gaussian (skewness ~ 0, excess kurtosis ~ 0) with standard deviation 0.028 .. 0.031 e^(n/2).
  The formula sigma = e^(n/2) sqrt((ln(T/2 pi) + 1)/(pi T)), T = 2515.3 (the 2000th zero), i.e. 0.0297 e^(n/2), is the variance of the omitted zeros (Section 1) and matches.
* [Numerical] The same Gaussian description holds at n = 14..26 (13 values; sd 0.0283 .. 0.0311, skewness -0.18 .. +0.13, excess kurtosis -0.11 .. +0.14, Section 1.1). Its theoretical basis is a central limit theorem for the omitted zeros under RH + LI (Rubinstein - Sarnak): conditional, not proved.
* [Heuristic, tested] Hence m_n(c) is, in expectation, the *occupation density* of the smooth curve g_n blurred by that Gaussian (Section 2). This "prime-free" profile correlates 0.89 .. 0.96 level by level with the real profile (n = 12..19, Section 3.2) and 0.82 - 0.86 for n = 25, 26, 27 (Sections 4 - 6).
* [Numerical] The real best intercept c(n) lies within 0.054 e^(n/2) (usually 0.02) of one of the three highest peaks of the smoothed model profile, for every n = 10..27 (Section 3.3). It is the highest peak for 13 of the 18 values, the second for 3 and the third for 2 (n = 14, 25).
  a(n) is 1.1 .. 1.9 times the model's maximum (mean 1.37, sd 0.21 for n = 10..27): the real counts are over-dispersed around the model, the model gives the *envelope*.
* [Computed] n = 25: the pre-registered prediction c_hull(25) = 3143625056 +- 10463 (made before the computation) was inside; the exact value is **c_hull(25) = 3143634039**, i.e. A232879(25) = -3143634039 (Section 4).
  A full count of all lines with c >= 3142000001 gives **a(25) = 1010 at c(25) = 3143446011** for that range of c. (Update 21 December: the count over ALL integer c, docs/EXHAUSTIVE_LEVELS.md, gives the same a(25), c(25), and the same for n = 26, 27.)
* [Computed] n = 26: pre-registered c_hull(26) = 8186369378 +- 17251 inside again; exact value **c_hull(26) = 8186375345** (A232879(26) = -8186375345), a(26) = 3368 at c(26) = 8186308831 for the scanned range (exhaustive over all c since 21 December, docs/EXHAUSTIVE_LEVELS.md), 0.024 e^(n/2) from the model's highest peak (Section 5).
* [Computed, prediction written down first] n = 27: predicted c_hull(27) = 21356566198 +- 28447, best line near one of three model peaks, a(27) about 2400 .. 4200. Found **c_hull(27) = 21356572033** (+5835, 0.5 sd), **a(27) = 2739 at c(27) = 21356506643**, 0.013 e^(n/2) from the model's highest peak (Section 6).
* [Numerical] The over-dispersion of the real counts around the model is the contribution of the zeros left out: with 250, 1000, 2000, 5000, 10000 zeros the level-by-level correlation at n = 27 rises 0.738, 0.831, 0.859, 0.905, 0.922 (and likewise for n = 25, 26; every one of 21 steps improves), and 1 - correlation is proportional to the sd of the omitted zeros (Section 3.4).
* What the model does *not* do: it does not predict which of the top peaks wins, nor the spike height (a(n) = 1.1..1.9 times the envelope), and it is an expectation under an ergodic assumption (Section 7). It gives a picture of why c(n) and delta(n) = c_hull(n) - c(n) look irregular
  although the ridge that carries them is smooth (a few smooth peaks whose positions the zeros fix, the winner decided by fine fluctuations).

## 1. The decomposition h = g + r, and the size of r  [theorem-based formula; numerical test]
The explicit formula (von Mangoldt / Riemann) gives for x > 2
  pi(x) = sum_m mu(m)/m * [ li(x^(1/m)) - sum_rho li(x^(rho/m)) ] + (small terms),
the sum over the non-trivial zeros rho = 1/2 + i gamma. Keep m in {1, 2, 3, 5, 6} and the first NZ = 2000 zeros (gamma <= T = 2515.29): call the result S(x). Then
  h(p) = n*pi(p) - p = g_n(p) + r(p),   g_n(x) = n*S(x) - x + n/2,
the n/2 being the mean of the jump of pi at a prime (pi(p) counts p itself; the smooth S is the average of pi(p-) and pi(p)). (src/structure/profile_theory.py, functions smooth_vec, g_on_grid.)
*The remainder.* Up to terms of size O(n) (m >= 7, the trivial zeros, the discreteness of the jump of pi), r(p) is the contribution of the zeros above T. Near x = e^n the factor n/ln x equals 1, and the term of one zero is -2 Re(x^rho/rho) (1 + O(1/n)): amplitude 2 x^(1/2)/|rho|.
With random phases the variance of the sum over gamma > T is 2x * sum_{gamma > T} 1/|rho|^2 = 2x * (ln(T/2 pi) + 1)/(2 pi T) using the density (1/2 pi) ln(t/2 pi) of zeros, so

  **sigma = e^(n/2) * sqrt( (ln(T/2 pi) + 1) / (pi T) )  =  0.0297 e^(n/2)**   for T = 2515.3.

[Numerical test, n = 12..19, src/structure/profile_residual.py, data/profile_residual_output.txt; all primes p in the window e^n +- 1.5 sqrt(6 n e^(3n/2)), i.e. down to depth 4.5 e^(n/2) below the top of the hill, 17 280 (n = 12) to 2 605 067 (n = 19) primes]:

| n | primes | sd of r / e^(n/2) | skewness | excess kurtosis | mean of r / e^(n/2) |
|---|--------|-------------------|----------|-----------------|---------------------|
| 12 | 17280 | 0.0280 | -0.10 | 0.23 | -0.0144 |
| 13 | 35068 | 0.0293 | 0.00 | 0.32 | -0.0115 |
| 14 | 71507 | 0.0300 | -0.03 | 0.01 | -0.0093 |
| 15 | 145990 | 0.0306 | 0.01 | 0.12 | -0.0066 |
| 16 | 299465 | 0.0286 | -0.03 | 0.03 | -0.0042 |
| 17 | 614852 | 0.0312 | 0.00 | 0.01 | -0.0028 |
| 18 | 1264015 | 0.0301 | 0.02 | 0.14 | -0.0022 |
| 19 | 2605067 | 0.0287 | 0.04 | -0.04 | -0.0015 |

Theory 0.0297; measured mean of the eight values 0.0296 (sd 0.0011). The mean of r is about -0.9 n in absolute terms (not a multiple of e^(n/2); irrelevant at the scale sigma, put in as MEAN_COEF = 0.9 in the code).
Reading: after removing the first 2000 zeros, what is left of n*pi(p) - p is *Gaussian noise of known size*, as the random-phase picture of the explicit formula predicts. This is a numerical statement about r on these ranges; it is not a proof that r has no structure
(it must have: it is a deterministic function of p).

### 1.1 The same test for n = 14..26, and stationarity  [Numerical; conditional theoretical basis]   (data/gauss_test_output.txt)
Same window; all its primes for n <= 19, a regular subsample of 1.5 million primes (every s-th prime, s odd) for n >= 20 (src/search/window_dump.c, src/structure/gauss_test.py), so that n = 20..26 can be reached (the sieve runs only to the top of the window, 1.03 e^n at n = 26):

| n | 14 | 16 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 |
|---|----|----|----|----|----|----|----|----|----|----|----|
| sd of r / e^(n/2) | 0.0300 | 0.0286 | 0.0301 | 0.0287 | 0.0311 | 0.0296 | 0.0295 | 0.0302 | 0.0283 | 0.0300 | 0.0295 |
| skewness | -0.03 | -0.03 | +0.02 | +0.04 | -0.07 | +0.02 | +0.13 | +0.08 | -0.09 | -0.18 | -0.15 |
| excess kurtosis | +0.01 | +0.03 | +0.14 | -0.04 | -0.08 | -0.08 | +0.03 | +0.14 | -0.11 | +0.04 | +0.11 |
| beyond 2 sd (Gauss 4.55 %) | 4.56 | 4.60 | 4.68 | 4.48 | 4.21 | 4.46 | 4.47 | 4.96 | 4.41 | 4.28 | 4.38 |
| beyond 3 sd (Gauss 0.27 %) | 0.28 | 0.27 | 0.39 | 0.29 | 0.31 | 0.23 | 0.30 | 0.32 | 0.21 | 0.34 | 0.45 |

The sd of the 13 values is 0.0296 on average (0.0283 .. 0.0311) against the formula 0.0297, the tails are those of a Gaussian, and the mean of r (the constant of about -0.9 n, -0.009 e^(n/2) at n = 14, below -0.001 e^(n/2) from n = 20 on) is negligible. So the Gaussian description of r also holds at the slopes n = 20 .. 26, which were not used when it was formulated.
*Stationarity.* Splitting the window into 5 consecutive parts, the sd of r changes by a factor 1.06 .. 1.53 (n = 14 .. 26) and the mean by less than 0.002 e^(n/2). For n <= 20 the sd *rises* with x as sqrt(x) * n / ln x predicts (n = 14: factor 1.29 across the window); for n >= 21 the window is narrow, the change has no direction
and is a random +-15 % fluctuation of the local sd (the window then holds only about 15 - 25 oscillations of the lowest omitted zero). The model uses one constant sigma; a refinement sigma(x) = sigma sqrt(x/e^n) n/ln x would change it by at most about 5 % at the relevant levels for n >= 20.
*What is and is not behind it.* Under RH and the linear independence of the ordinates of the zeros over Q (LI), Rubinstein and Sarnak (1994) show that the oscillating part of pi(x) has a limiting logarithmic distribution: that of a sum 2 Re(X_gamma / rho) over independent uniform phases X_gamma. The part of that sum above gamma = T has many independent terms, none of them dominant
(largest term / sd ~ T^(-1/2)), so it is Gaussian by the central limit theorem with exactly the variance used in Section 1. That is a statement about the logarithmic average over all x, under two unproved hypotheses; its application to the short window near e^n (the "ergodic step") is what the table above tests, and it is a test, not a proof.

## 2. The count profile as an occupation density  [Heuristic]
Let c be an integer with gcd(c, n) = 1 (otherwise no prime with h(p) = c except possibly p | gcd, so m_n(c) <= 1; Theorem 2 of C_SEQUENCE.md). The primes with h(p) = c satisfy p = -c mod n, a single class of the phi(n) classes, with
density 1/(phi(n) ln x) near x. Given such a prime, h(p) lies on the lattice -p + n Z, and r(p) = c - g_n(p) has density n * f_sigma(c - g_n(p)) (f_sigma the Gaussian density; the factor n is the lattice spacing). So
  E[ m_n(c) ] = mu_n(c) = (1/phi(n)) * Integral f_sigma(c - g_n(x)) * (n/ln x) dx  ~  (1/phi(n)) * Integral f_sigma(c - g_n(x)) dx        (gcd(c, n) = 1),   (n/ln x = 1 at x ~ e^n),
and mu_n(c) = 0 for gcd(c, n) > 1. In words: m_n(c) is the *local time* of the curve h at the level c; the curve is the smooth hill g_n (height c_hull, width sqrt(2 n e^n d) at depth d below the top) blurred by sigma; the number of primes whose h-value falls on the level c
is proportional to the time the blurred hill spends at that level. No prime is used anywhere: the profile mu_n is computed from 2000 numbers (the zeros) and the Gaussian width (src/structure/profile_theory.py, mu_profile).
Where g_n has a flat piece (a local extremum of the zeros' oscillation near the top of the hill) the occupation density has a *peak*: the "ridge" of Section 3.5 of C_SEQUENCE.md.

## 3. Tests against real data
### 3.1 What is compared
For each n the window of levels [c_hull(n) - 3 e^(n/2), c_hull(n)] is used; real counts m_n(c) from the primes (sieve, exact), model counts mu_n(c) from Section 2, only admissible c (gcd(c, n) = 1).

### 3.2 Level-by-level correlation, n = 12..19  [Numerical]   (data/profile_residual_output.txt)
| n | correlation real vs prime-free model | the same, smoothed over 5 phi(n) levels | mean real | mean model | position of the smoothed maximum: real / model (depth c_hull - c) |
|---|------|------|------|------|---------------|
| 12 | 0.936 | 0.995 | 26.58 | 26.54 | 418 / 420 |
| 13 | 0.946 | 0.998 | 11.45 | 11.42 | 723 / 729 |
| 14 | 0.914 | 0.977 | 31.50 | 31.51 | 786 / 792 |
| 15 | 0.891 | 0.972 | 30.21 | 30.25 | 474 / 2304 (double peak) |
| 16 | 0.924 | 0.969 | 39.17 | 39.13 | 1888 / 1882 |
| 17 | 0.937 | 0.971 | 28.25 | 28.22 | 1591 / 1569 |
| 18 | 0.955 | 0.968 | 103.66 | 103.46 | 1244 / 1142 |
| 19 | 0.892 | 0.921 | 39.57 | 39.65 | 11732 / 13701 |

The mean agrees to 0.1 .. 0.3 %, the correlation level by level is 0.89 .. 0.96 (mean 0.92). (A variant that uses the *empirical* distribution of r instead of the Gaussian gives 0.89 .. 0.96 as well: the Gaussian is not the limiting factor.)
At n = 15 and n = 19 the smoothed maximum of the model sits on a different one of two almost equal peaks than the real one.

### 3.3 Where the best line sits: n = 10..27  [Numerical]   (data/profile_theory_output.txt; src/structure/profile_theory.py 10 28)
Model: the highest peak of mu_n smoothed over 5 phi(n) levels (c_model, height mu_max). Column "nearest top-3 peak": which of the three highest peaks is closest to the known c(n), and how far (c_peak - c(n)).
For n <= 19 sigma was checked on the data (Section 1); **n = 20..24 are out of sample** (sigma from the formula, no data used); n = 25, 26, 27 are from the exact computations of Sections 4, 5, 6 (honest status: the model uses no information about c(n) or a(n), so every row compares a prime-free model with data; but for n <= 26 I knew the best line (or, for n = 25, 26, a lower bound from a restricted search) when I computed the model's peaks, so these rows are not blind tests of the position. Only n = 27 was fixed in writing in advance, data/prediction_n27.txt, Section 6).

| n | c(n) | model peak c_model | c_model - c(n) | a(n) | mu_max | a/mu_max | nearest top-3 peak (rank, distance, units e^(n/2)) |
|---|------|--------------------|----------------|------|--------|----------|------------------------------------|
| 10 | 2603 | 2611 | +8 | 52 | 33.2 | 1.57 | #1, +8 (+0.054) |
| 11 | 6497 | 6389 | -108 | 27 | 14.0 | 1.93 | #2, -12 (-0.049) |
| 12 | 15967 | 15959 | -8 | 79 | 65.2 | 1.21 | #1, -8 (-0.020) |
| 13 | 39825 | 39814 | -11 | 50 | 33.7 | 1.48 | #1, -11 (-0.017) |
| 14 | 98899 | 100459 | +1560 | 102 | 67.5 | 1.51 | #3, -22 (-0.020) |
| 15 | 253574 | 251749 | -1825 | 93 | 62.4 | 1.49 | #2, +33 (+0.018) |
| 16 | 638591 | 638601 | +10 | 117 | 101.6 | 1.15 | #1, +10 (+0.003) |
| 17 | 1621247 | 1621271 | +24 | 121 | 99.3 | 1.22 | #1, +24 (+0.005) |
| 18 | 4132129 | 4132229 | +100 | 391 | 318.0 | 1.23 | #1, +100 (+0.012) |
| 19 | 10566544 | 10564666 | -1878 | 141 | 104.4 | 1.35 | #2, +200 (+0.015) |
| 20 | 27128411 | 27128363 | -48 | 558 | 511.7 | 1.09 | #1, -48 (-0.002) |
| 21 | 69801853 | 69801532 | -321 | 587 | 436.5 | 1.34 | #1, -321 (-0.009) |
| 22 | 180191043 | 180190473 | -570 | 1069 | 697.0 | 1.53 | #1, -570 (-0.010) |
| 23 | 466343633 | 466347488 | +3855 | 503 | 396.0 | 1.27 | #1, +3855 (+0.039) |
| 24 | 1209439339 | 1209443027 | +3688 | 2572 | 2116.0 | 1.22 | #1, +3688 (+0.023) |
| 25 | 3143446011 | 3143507363 | +61352 | 1010 | 814.9 | 1.24 | #3, +7190 (+0.027) |
| 26 | 8186308831 | 8186319343 | +10512 | 3368 | 2037.6 | 1.65 | #1, +10512 (+0.024) |
| 27 | 21356506643 | 21356497469 | -9174 | 2739 | 2197.1 | 1.25 | #1, -9174 (-0.013) |

Reading:
* For 13 of the 18 values the best line is within 0.054 e^(n/2) of the model's *highest* peak (11 of them within 0.025); in all 18 it is within 0.054 e^(n/2) of one of the three highest. For n = 20, 21, 22, 24 (out of sample) the model's top peak is 48, 321, 570, 3688 levels from c(n), i.e. 0.002 .. 0.023 e^(n/2).
  (A rough null: the top-3 peaks cover less than 0.3 of the region of width ~1.5 e^(n/2) in which c(n) can lie, so a hit in all 18 cases by chance alone is very unlikely; I did not compute a formal p-value because the peaks and the levels are not independent.)
* a(n)/mu_max has mean 1.37 and sd 0.21 (range 1.09 .. 1.93); for n >= 14 mean 1.32, sd 0.16. So the *size* of a(n) is predicted to about 20 % by an expectation computed without primes. The factor > 1 is what the maximum of an over-dispersed field does (Fano factor variance/mean of the real counts 1.4 .. 11).
* n = 25 is the case where the best line is *not* at the highest peak: it is at the third (7190 levels = 0.027 e^(n/2) away), where the real count has a sharp spike (Section 4). So the model does not decide between the top peaks.
* [Not a claim of causality] The model gives *where to look* (the three highest peaks) and *how many points to expect* (envelope); the exact winner among them is decided by the fine fluctuation.

### 3.4 The over-dispersion is the missing zeros  [Numerical]   (src/structure/nz_test.py; data/nz_test_n25_output.txt, _n26_, _n27_)
The real counts scatter around the model much more than Poisson noise would (D = mean((m - mu)^2 / mu) = 40 .. 120 for NZ = 2000, Poisson: 1). If this is caused by the zeros above the 2000th, which the model replaces by Gaussian noise, then putting *more zeros into g_n* must improve the agreement.
Test: NZ = 250 .. 10000 zeros in g_n, sigma recomputed from the NZ-th ordinate each time (zeros 2001 .. 10000: data/zeta_zeros_2001_10000.txt, computed by src/structure/rs_zeros.py from the sign changes of the Riemann - Siegel Z(t) with linear interpolation; compared with mpmath's zetazero at 45 zeros including the 10000th: error <= 3.3e-4, i.e. a phase error below 0.01 rad at ln x = 27). Level-by-level correlation of real and model counts on [c_hull - 3 e^(n/2), c_hull] and D, from the exact scans of n = 25, 26, 27:

| NZ | sigma / e^(n/2) | corr n=25 | corr n=26 | corr n=27 | D n=25 | D n=26 | D n=27 |
|----|------|------|------|------|------|-------|-------|
| 250 | 0.0600 | 0.636 | 0.716 | 0.738 | 69.8 | 163.0 | 151.4 |
| 500 | 0.0480 | 0.690 | 0.748 | 0.774 | 67.7 | 151.1 | 142.6 |
| 1000 | 0.0379 | 0.735 | 0.807 | 0.831 | 59.5 | 130.4 | 129.6 |
| 2000 | 0.0297 | 0.824 | 0.828 | 0.859 | 41.5 | 115.5 | 103.9 |
| 3000 | 0.0257 | 0.853 | 0.844 | 0.870 | 38.0 | 111.3 | 96.1 |
| 5000 | 0.0213 | 0.881 | 0.871 | 0.905 | 31.9 | 83.5 | 81.1 |
| 7500 | 0.0183 | 0.899 | 0.898 | 0.918 | 28.0 | 71.9 | 70.7 |
| 10000 | 0.0164 | 0.909 | 0.904 | 0.922 | 24.9 | 69.1 | 64.4 |

All 21 steps (3 values of n, 7 increments of NZ) improve the correlation, and all 21 lower D. The disagreement 1 - corr is roughly proportional to the standard deviation of the omitted zeros: 1 - corr ~ sigma^alpha with alpha = 1.13, 0.84, 0.97 (n = 25, 26, 27), and a straight-line fit 1 - corr = a*sigma + b gives a = 6.6, 4.4, 4.4 with b = -0.016, +0.033, +0.008, i.e. an intercept compatible with 0:
corr -> 1 when all zeros are used (which must be true: with all zeros the curve is exact). So the over-dispersion of Sections 3.2 - 4 is, statistically, the contribution of the zeros that were left out, and the improvement is what the best-line model gains when the zeros 2001 .. 10000 are included.
What it does not show: that the remaining disagreement at NZ = 10000 (corr 0.90 - 0.92, D = 25 - 69) vanishes at some finite NZ (extrapolation only), nor that the *fine* fluctuation which decides the winner among the top peaks is predictable: the position of the model's highest peak relative to the real smoothed maximum stays between -0.010 and +0.022 e^(n/2) for NZ = 10000 (n = 25: +0.022, n = 26: +0.020, n = 27: -0.010).
*Does the hull prediction sharpen too?* (src/structure/nz_hull_test.py, data/nz_hull_test_output.txt.) d(n) = (c_hull(n) - max g_n) / e^(n/2) for the known c_hull(12..27), with NZ zeros in g_n. The mean of d is the calibration constant (the omitted zeros push the maximum up by that much); the sd over n is the prediction error:

| NZ | 500 | 1000 | 2000 | 5000 | 7500 | 10000 |
|----|-----|------|------|------|------|-------|
| mean d (n = 12..27) | 0.0895 | 0.0745 | 0.0542 | 0.0338 | 0.0276 | 0.0237 |
| sd of d (n = 12..27) | 0.0255 | 0.0184 | 0.0170 | 0.0128 | 0.0137 | 0.0113 |
| error at n = 25, 26, 27 when the constant is fitted on n = 12..24 only | | | +0.033, +0.013, +0.008 | +0.003, +0.009, +0.008 | -0.009, +0.020, +0.014 | -0.007, +0.015, +0.010 |

The calibration constant falls roughly in proportion to sigma (0.0895 -> 0.0237: the omitted zeros contribute less and less), and the sd of the prediction error falls from 0.017 (2000 zeros) to 0.011 (10000 zeros) e^(n/2): a modest gain, not a dramatic one, and with only three out-of-sample values the pattern in the last row (rms 0.022, 0.007, 0.015, 0.011) is within noise. So with the zeros up to 10000 the same method predicts c_hull to about +-0.011 e^(n/2) (1 sd) instead of +-0.017; no better prediction than that is claimed.
Practical consequence for a future test: for n = 28 (e^14 = 1.2e6) one sd would be about 14 000 levels.

## 4. n = 25: a prediction, then an exact computation  [Computed]
*Pre-registered* (17 December 2026, C_SEQUENCE.md Section 4): c_hull(25) = 3143625056 +- 10463 (+- 16633 with 500 zeros). *Computed* (20 December 2026, src/search/profile_dump.c): a sieve of all primes up to 3.2978e11 = 4.58 e^25, keeping for every level c in [3142000001, 3143634039]
the number of primes with 25 k - p = c (uint16 counters; 8 minutes; 1.1e9 numbers / s). Result (data/compare_exact_n25_output.txt; the full profile is regenerated by the commands in Section 8):
* **c_hull(25) = 3,143,634,039**, attained at p = 71,475,605,611, k = pi(p) = 2,984,769,586. The difference to the prediction is +8983, i.e. 2.15 sd (the quoted +-10463 is 2.5 sd, sd = 4185), so inside the interval; the 500-zero prediction 3143629557 was also inside its +-16633.
  Independent check with Lucy's algorithm (src/crosschecks/lucy_pi_check.py, numpy, a few seconds; a different method from the sieve): pi(p) = 2984769586, pi(p-1) = 2984769585, p prime, 25*pi(p) - p = 3143634039. Hence **A232879(25) = -3143634039**.
  (The value of this check for OEIS: the hull program of the repository needs ~45 minutes for 3.3e11; the counting sieve is a second, independent computation.)
* **max_c m_25(c) = 1010 at c = 3,143,446,011** (depth 188,028 = 0.701 e^(n/2) below the support line; next levels: 1008 at 3143446026, 987 at 3143446577, 986 at 3143498248). So a(25) = 1010 and c(25) = 3143446011 *for all lines with c in [3142000001, 3143634039]*,
  which covers every line within 6.1 e^(n/2) of the support line (the best lines for n <= 24 are within 2.2 e^(n/2)). Lines with c < 3142000001 were not counted: they are not excluded by this computation, only by the expectation of Section 2
  (which gives them far fewer points: the model value beyond depth 1 e^(n/2) is below about 250 while a(25) = 1010). The earlier statement "a(25) >= 1010" can therefore be read as "a(25) = 1010 unless a line deeper than 6.1 e^(n/2) has more points". [Update 21 December 2026: no such line exists; the exhaustive count over all c (docs/EXHAUSTIVE_LEVELS.md) found none, so a(25) = 1010 exactly.]
* Level-by-level correlation of the real profile with the prime-free model, 644 010 admissible levels in [c_hull - 3 e^(n/2), c_hull]: **0.824**; means 201.24 (real) and 200.84 (model). Smoothed (100 levels): correlation 0.827; real maximum 929.7 at depth 135,827; model maximum 814.9 at depth 126,676 (shift 9151 = 0.034 e^(n/2)).
* Top model peaks and the real smoothed values there: c = 3143507363 (model 814.9, real 680), 3143594867 (623.6, real 545), 3143453201 (529.2, real 434); the best line, at 3143446011, lies 7190 below the third peak where the real profile has a narrow spike of about 930 (Figure).

![n = 25](img/profile_n25.png)

*Figure (src/structure/profile_figure.py).* Upper panel: real counts (blue) and the model made from the zeros alone (orange), both averaged over 100 levels, against depth below the support line. The model reproduces the four main humps
(depth 0.15, 0.31, 0.47, 0.67); the real profile is higher by a factor 1.1 .. 1.7 on the humps and has sharper spikes (over-dispersion). Lower panel: level-by-level counts around the best line; the model is a smooth envelope (the orange hill)
and the real profile has a narrow mountain of width ~ +-3000 levels centred about 7000 levels to the left of the model's peak.

## 5. n = 26  [Computed]
[Computed, 20 December 2026]. *Pre-registered* (17 December): c_hull(26) = 8186369378 +- 17251 (500 zeros: 8186376811 +- 27423).
*Computed* with the same program, `./profile_dump 26 0.9 1.1 8185000000 8187500000` (primes up to 1.1 e^26 = 2.153e11, about 8 minutes; levels c in [8185000001, 8186375345], i.e. down to depth 3.1 e^(n/2); data/compare_exact_n26_output.txt):
* **c_hull(26) = 8,186,375,345**, at p = 195,791,070,353 = 1.0003 e^26, k = pi(p) = 7,845,286,373 (confirmed by Lucy's algorithm, src/crosschecks/lucy_pi_check.py: pi(p) = 7845286373, pi(p-1) = 7845286372, 26 pi(p) - p = 8186375345). Difference to the prediction +5967 = 0.86 sd (sd = 17251/2.5 = 6900), inside; the 500-zero value (-1466) is inside too. **A232879(26) = -8186375345.**
  The same program run over the full range (`./profile_dump 26 0.3 4.58 8185000000 8187500000`: all primes up to 4.58 e^26 = 8.96e11 > e^(26+1.5), 36 minutes) returns the identical maximum and the identical profile, so c_hull(26) is rigorous in the sense of FINDINGS.md Section 3 (n pi(x) - x < 0 for x > e^(n+3/2) by Rosser - Schoenfeld).
* **a(26) = 3368 at c(26) = 8,186,308,831** (unique maximum; next levels 3361 at 8186309021 and 8186309195, 3342 at 8186309189) for all lines with c >= 8185000001 (depth <= 3.1 e^(n/2); the best lines for n <= 24 are within 2.2 e^(n/2), for n = 25 at 0.7). delta(26) = 66514 = 0.150 e^(n/2) = 0.44 n e^(n/3): exactly the typical size of Section 3.2 (n = 25 was the outlier).
* The model's highest peak is at 8186319343 (mu = 2037.6), **10,512 levels = 0.024 e^(n/2) from the best line**; a(26)/mu_max = 1.65. Level-by-level correlation with the prime-free model on [c_hull - 3 e^(n/2), c_hull]: **0.828** (612 573 admissible levels); means 464.8 (real) and 463.4 (model).
  Smoothed (60 levels): real maximum 3235 at depth 66498, model maximum 2038 at depth 56002 (shift 10496 = 0.024 e^(n/2)). Real smoothed values at the three highest model peaks: 2795, 1094, 1001 (model 2038, 1148, 657).
So at n = 26 the best line is at the model's highest peak (as for 11 of the 16 earlier n) and again 1.4 .. 1.7 times its height.

## 6. n = 27: written down first, then computed  [Prediction, then Computed]
*Before any computation reaching e^27* (20 December 2026; data/prediction_n27.txt, sha256 f4a37782f60e84e84146206f9716895de09f0a0ae823fa5182d3b2d15f44bad0; the same message was sent to the author before the scan was started), the model of Sections 1 - 3 (2000 zeros, calibration constant 0.0510 e^(n/2) from n = 12..24) gave:
* c_hull(27) = 21356566198 +- 28447 (2.5 x 0.0156 e^(n/2); cautious reading +- 40118);
* the three highest ridge peaks c = 21356497469 (mu = 2197), 21356310482 (845), 21355983167 (744); c(27) within 0.054 e^(n/2) = 39400 of one of them; a(27) = 1.1 .. 1.9 times the peak value, about 2400 .. 4200 if the first peak wins.
*Computed* (`./profile_dump 27 0.9 1.1 21354000000 21356700000`; all primes up to 1.1 e^27 = 5.85e11; about 15 minutes; levels c in [21354000001, 21356572033], depth up to 3.5 e^(n/2); data/compare_exact_n27_output.txt):
* **c_hull(27) = 21,356,572,033**, at p = 531,775,155,419 = 0.9995 e^27, k = 20,486,360,276 (Lucy: pi(p) = 20486360276, pi(p-1) = 20486360275, 27 pi(p) - p = 21356572033). Difference to the prediction **+5835 = 0.008 e^(n/2) = 0.5 sd**: inside the interval. A232879(27) = -21356572033.
  Status: **rigorous** in the sense of the repository (FINDINGS.md Section 3): the run `./profile_dump 27 0.9 4.5 21354000000 21356700000 n27full.ck` sieved all primes up to 4.5 e^27 = 2.394e12 > e^(27+3/2) (87 174 617 329 primes, about 80 minutes with one restart from a checkpoint) and returns the same maximum, `MAXH 21356572033 at p=531775155419 k=20486360276`, and the identical profile (data/n27_full_scan_summary.txt). The first, shorter run stopped at 1.1 e^27.
* **a(27) = 2739 at c(27) = 21,356,506,643** (unique maximum; next 2723 at 21356506672, 2721 at 21356506249), depth 65390 = 0.090 e^(n/2) = 0.30 n e^(n/3); c(27) is **9174 levels = 0.013 e^(n/2) from the model's highest peak**, a(27) / mu_max = 1.25: inside the predicted range (2400 .. 4200).
* Level-by-level correlation with the prime-free model on [c_hull - 3 e^(n/2), c_hull]: **0.859** (1 458 833 admissible levels; means 388.9 real, 389.2 model); smoothed (90 levels) real maximum 2616 at depth 65369 vs model maximum 2197 at depth 74564 (shift 0.013 e^(n/2)).
  Real smoothed values at the three highest model peaks: 2272, 614, 249 (model 2197, 845, 744): the first two humps agree well; for the third, the real hump (about 1800 at depth 0.72 e^(n/2)) is higher and 0.09 e^(n/2) shallower than the model's (744 at depth 0.81), i.e. right structure, wrong position by about three sigma.

![n = 27](img/profile_n27.png)

*Figure, n = 27 (same layout as for n = 25).* The model's first hump (orange, depth 0.10) is where the real best line is; in the lower panel the real counts near the best line are 10 - 25 % above the model's envelope and show hump-like structure of width about 2000 levels.
Result: all three pre-registered statements (hull intercept, position of the best line, size of a(27)) hold. This is the cleanest test so far (n = 25: best line at the third peak, +2.15 sd), but it is one more case, not a proof, and the three statements were chosen with the n <= 26 experience in view.

## 7. What this is and is not
* It is a **heuristic expectation**: mu_n(c) is the mean of the occupation density if r behaves like Gaussian noise independent of g_n. The real r is a fixed deterministic function. The model is good for the smooth part (correlation 0.9 at n = 12..19, 0.82 - 0.86 at n = 25, 26, 27), not for the fine fluctuations that decide the maximum.
* The over-dispersion (Fano 1.4 .. 11 in the early measurements, a/mu_max = 1.1 .. 1.9) is explained as far as it can be tested: it is the effect of the omitted zeros (Section 3.4), and it shrinks steadily as zeros are added (corr 0.82 - 0.86 with 2000 zeros, 0.90 - 0.92 with 10000). What remains at NZ = 10000 (D = 25 - 69 against Poisson 1) is not shown to vanish at finite NZ.
* The location error (best line vs the nearest of the top three peaks) is 0.002 .. 0.054 e^(n/2) in all 18 cases but the winner among the top three peaks is not predicted.
* Not proved, and not provable by computation: Gaussianity of r in the window near e^n and the ergodic step. What is done: the Gaussian description is tested at 13 values n = 14..26 (Section 1.1; sd, skewness, kurtosis, tails, stationarity), and it follows from a central limit theorem under RH and LI for the logarithmic average over all x (Rubinstein - Sarnak) - both hypotheses are open. The Section 1 formula for sigma is a back-of-envelope computation (random phases, zero density, the Lindeberg condition holds because every term is small), not a theorem. The local sd fluctuates by about +-15 % between sub-windows at n >= 21.
* Literature: no paper was found on the count profile of the prime graph at integer slopes in terms of the zeros of zeta; the explicit formula itself and the Chebyshev bias (Rubinstein-Sarnak 1994) are classical, and the occupation-density picture (local time of a smooth curve plus noise) is standard.
  Extended search, 20 December 2026 (web search only, about a dozen queries combining: support function / convex hull / tangent lines of the prime graph, integer slope, intercept, zeros of zeta, explicit formula, occupation density / local time, Chebyshev bias): found the papers of Kominers - Mrazovic - Pomerance - Sole (arXiv 2605.22752, and the later version on Pomerance's page, lineprime062626.pdf; lines covering the prime graph, bounds on B(n), no intercepts, no zeros of zeta in connection with hull or lines), Pomerance 1979 and McNew 2018 (hull), A232879 (Phelan; at the time of writing the OEIS page listed 21 terms, a(1)..a(21) = -1 .. -69814219, comment "verified for primes below 2*10^9", no mention of zeros), A373813 (line cover, Sigrist - Sloane), A376187 (Reble). Nothing on c(n), on the count profile of the lines, or on the Fourier / zeros-based structure of the hull.
  Limits of the search: the OEIS database search box and Google Scholar could not be queried directly from here, so the OEIS check of the data rows (-1, 1, 4, 11, 28, 71, ...) and (2, 3, 4, 8, 8, 20, ...) rests on web-search hits only. Absence of hits is not proof of absence; this is **not** a claim of priority.
* Practical remark: for exploring c(n) numerically a plain counting sieve (profile_dump.c: one pass, ~1.1e9 numbers/s, a counter per level) is much faster than the convex-hull program (128-bit cross products per prime). n = 25 (all primes to 3.3e11) took 8 minutes.

## 8. Reproduce
```
python3 src/structure/profile_theory.py 10 28                      # Section 3.3 table (data/profile_theory_output.txt); about 2 min; numpy, scipy
python3 src/structure/profile_residual.py 12 13 14 15 16 17 18 19  # Sections 1 and 3.2 (data/profile_residual_output.txt); sieves to 4 e^n; about 5 min; numpy
gcc -O3 -o profile_dump src/search/profile_dump.c -lm
./profile_dump 25 0.3 4.58 3142000000 3143634039 > n25.txt         # Section 4; about 8 minutes, 8 GB RAM is plenty (counters: 3.3 MB)
python3 src/structure/compare_exact.py 25 n25.txt                  # data/compare_exact_n25_output.txt
./profile_dump 26 0.9 1.1 8185000000 8187500000 > n26.txt       # Section 5; primes to 1.1 e^26, about 8 minutes (0.3 4.58 instead of 0.9 1.1: all primes to 4.58 e^26, about 25 minutes)
python3 src/structure/compare_exact.py 26 n26.txt                  # data/compare_exact_n26_output.txt
python3 src/crosschecks/lucy_pi_check.py                           # independent pi(p) for the two hull primes (data/lucy_pi_check_output.txt); seconds
./profile_dump 27 0.9 1.1 21354000000 21356700000 > n27.txt        # Section 6, the n = 27 test; about 13 minutes
./profile_dump 27 0.9 4.5 21354000000 21356700000 n27full.ck > n27full.txt   # Section 6, rigorous range (4.5 e^27 > e^(27+3/2)); 80 minutes; the checkpoint file lets a killed run resume
python3 src/structure/rs_zeros.py > data/zeta_zeros_2001_10000.txt   # the zeros 2001 .. 10000 used by Section 3.4; 10 seconds
gcc -O3 -o window_dump src/search/window_dump.c -lm; python3 src/structure/gauss_test.py ./window_dump 14 16 18 19 20 21 22 23 24 25 26   # Section 1.1 (data/gauss_test_output.txt); about 25 minutes
python3 src/structure/nz_test.py 27 data/profile_scans/profile_n27.txt.gz 250 500 1000 2000 3000 5000 7500 10000 --more data/zeta_zeros_2001_10000.txt   # Section 3.4 (data/nz_test_n27_output.txt); 1 minute
python3 src/structure/nz_hull_test.py 12 27 --more data/zeta_zeros_2001_10000.txt     # Section 3.4, last paragraph (data/nz_hull_test_output.txt); about 20 minutes
python3 src/structure/profile_figure.py 25 n25.txt                 # docs/img/profile_n25.png
```
The three scans are stored gzip-compressed in data/profile_scans/ (profile_n25.txt.gz 4.5 MB, profile_n26.txt.gz 2.4 MB, profile_n27.txt.gz 6.5 MB: first line `MAXH ...`, then `c count` for every level with a positive count); compare_exact.py and profile_figure.py read them directly, e.g. `python3 src/structure/compare_exact.py 27 data/profile_scans/profile_n27.txt.gz`. (Scans of n = 26, 27 cover primes up to 1.1 e^n; the n = 25 scan up to 4.58 e^25.)
