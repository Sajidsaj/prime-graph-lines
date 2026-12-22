# Zeros of the Riemann zeta function in the convex hull of the prime graph   (computer-assisted; not peer reviewed)

Tags as in C_SEQUENCE.md: **[Proved]** (classical theorem, cited), **[Computed]** (exact finite computation), **[Numerical]** (observed, no proof), **[Heuristic]** (a sketch or model).

**In one paragraph.** For a real slope s let H(s) = max_k (s*k - prime(k)) be the support function of the prime graph (for integer s = n this is c_hull(n) = -A232879(n)). Write
H(s) = s*R(e^s) - e^s + e^(s/2) * theta(s), with R = Riemann's function. The explicit formula for pi(x) says that the fluctuation theta(s) is made of the zeros of zeta: to first order
theta(s) = const - 2 * sum over zeros Re( e^(i*gamma*s) / rho ). Computed from the hull of all primes <= 1.3e11 (10 <= s <= 24.09), the Fourier spectrum of theta(s) has a peak at each of the first eight zeros
gamma = 14.13, 21.02, 25.01, 30.42, 32.94, 37.59, 40.92, 43.33 (about 90 - 100 % of the predicted height for the first two, with the predicted phase), and a non-linear prediction with 2000 zeros reproduces theta(s) at slopes that were not used for calibration with correlation 0.992.
The principle is a consequence of a classical theorem; I did not find this display of it for the hull in the literature (a limited search), and nothing here is a new theorem.

![spectrum](img/hull_spectrum.png)

*Top: theta(s) computed from the hull vertices of all primes <= 1.3e11 (blue) and the sum of the first three zeros plus a constant (orange). Bottom: Fourier amplitude of theta(s); the dotted lines are the zeros, the circles the heights the explicit formula predicts.*

## 1. Set-up
* **[Computed]** The hull vertices (k, prime(k)) of all primes <= LIMIT (src/crosschecks/convex_hull.c, `./hull LIMIT`, which writes vertices.txt). Here LIMIT = 1.3e11: 5 296 138 250 primes, 1521 vertices, data/hull_vertices_1.3e11.txt (and 506 vertices for LIMIT = 2e9, data/hull_vertices_2e9.txt).
  This run (a second, independent execution, about 32 minutes on one core) reproduces the table c_hull(1..24) of PROOFS.md and McNew's counts of convex primes (3 6 12 22 36 65 121 223 413 756 1409 below 10^1..10^11).
  For any real s, H(s) is the maximum of s*k - p over the vertices. By the Rosser-Schoenfeld argument of PROOFS.md the maximum is attained below e^(s+1.5), so H(s) is exact for s <= ln(LIMIT) - 1.5 = 24.09 (for non-integer s the same argument is used; it was not written out separately).
* theta(s) := (H(s) - (s*R(e^s) - e^s)) / e^(s/2). For 10 <= s <= 24.09 (3523 grid points, step 0.004): mean 0.323, sd 0.201, min -0.424, max 0.787. It is positive at 94 % of the grid points (87 % for s >= 18).
* **[Proved, classical]** (Riemann 1859, von Mangoldt 1895) pi(x) = sum_m mu(m)/m * ( li(x^(1/m)) - sum_rho li(x^(rho/m)) ) with the usual midpoint convention at jumps; in the programs the terms m = 1, 2, 3, 5, 6 are used.
* **[Heuristic]** Linearisation. At x = e^s, s*li(x^rho) = x^rho/rho * (1 + O(1/(|rho| s))), so a pair of zeros rho = 1/2 +- i*gamma contributes -2*e^(s/2)*Re(e^(i*gamma*s)/rho) to s*pi(x) - x. Evaluating at x = e^s gives the "coherent part"
  C(s) = -2 * sum_{gamma > 0} Re( e^(i*gamma*s) / rho ), about -2*sum sin(gamma*s)/gamma. The true maximum is taken over a window of x around e^s (half-width of order e^(3s/4)); zeros with gamma much larger than e^(s/4) change phase inside that window, so the maximum picks up
  an extra positive amount ("excess of the maximum", mean 0.322 in units of e^(s/2)) and the high-frequency part of C is washed out.

## 2. The linear part and the spectrum
**2.1 Correlation of theta(s) with C(s) [Numerical]** (10 <= s <= 24.09; no parameter fitted):

| zeros used in C(s) | 1 | 2 | 3 | 5 | 8 | 12 | 20 | 50 | 500 | 2000 |
|---|---|---|---|---|---|---|---|---|---|---|
| correlation with theta | 0.445 | 0.544 | 0.573 | 0.598 | 0.614 | 0.619 | 0.624 | 0.617 | 0.584 | 0.575 |

With only zeros gamma <= kappa*e^(s/4) in C(s) the correlation is 0.689 (kappa = 1), 0.659 (kappa = 2), 0.617 (kappa = 4). The best linear description therefore uses a modest number of zeros and is better if the cut follows e^(s/4), as the heuristic of Section 1 suggests. theta - C has mean 0.322.

**2.2 Spectrum [Numerical].** Amplitude spectrum of theta(s) - mean (Hann window, resolution about 0.9 in omega). The ten largest peaks are at omega = 14.19, 20.98, 25.02, 30.50, 33.01, 37.61, 43.54, 40.98, 49.76 (amplitudes 0.129, 0.099, 0.061, 0.044, 0.044, 0.033, 0.031, 0.026, 0.023) and 10.85 (0.022);
all but the last lie within 0.21 of a zero (gamma_1..gamma_8 and gamma_10 = 49.77). The median amplitude over 8 < omega < 60 is 0.014. Heights at the zeros and halfway to the next zero:

| j | gamma_j | amplitude at gamma_j | halfway to gamma_(j+1) | predicted 2/abs(rho_j) | fitted/predicted | phase difference (rad) |
|---|---|---|---|---|---|---|
| 1 | 14.135 | 0.128 | 0.015 | 0.141 | 0.91 | +0.19 |
| 2 | 21.022 | 0.099 | 0.007 | 0.095 | 0.94 | 0.00 |
| 3 | 25.011 | 0.061 | 0.013 | 0.080 | 0.66 | -0.02 |
| 4 | 30.425 | 0.043 | 0.004 | 0.066 | 0.64 | +0.19 |
| 5 | 32.935 | 0.043 | 0.003 | 0.061 | 0.61 | +0.09 |
| 6 | 37.586 | 0.033 | 0.014 | 0.053 | 0.55 | +0.14 |
| 7 | 40.919 | 0.025 | 0.020 | 0.049 | | |
| 8 | 43.327 | 0.028 | 0.010 | 0.046 | | |

(fitted/predicted and the phase come from a least-squares fit of theta(s) on 1, cos(gamma_j s), sin(gamma_j s), j = 1..6, with the frequencies fixed to the zeros; phase difference = fitted phase - predicted phase.) The first two zeros appear with the predicted phase and 91 % and 94 % of the predicted height;
the higher ones are damped more and more, which is what the maximum operation of Section 1 does (this reading is a heuristic; I have not derived the damping factor). A free fit of three sinusoids, started at the zeros, ends at omega = 14.188, 21.013, 25.052 (zeros: 14.135, 21.022, 25.011), i.e. the frequencies are recovered to 0.4 %, 0.04 %, 0.2 %.
In words: from the hull of the primes up to 1.3e11 one can *measure* the first zero of zeta to about half a percent. (With the hull to 2e9 only, the first three peaks are already there: 14.21, 20.99, 25.18.)
The fit with the six zeros explains R^2 = 0.39 of the variance of theta; with the theory's own coefficients (only the constant fitted) 0.34.

**2.3 The integer slopes alone [Numerical].** A232879 samples theta at s = n only. Then sin(gamma*n) depends only on gamma mod 2*pi, so the zeros are folded (14.13 -> 1.568, 21.02 -> 2.172, 25.01 -> -0.122 mod 2*pi) and 24 terms cannot separate them. The real-slope support function is the right object; the sequence is a sampling of it.

## 3. The non-linear prediction [Numerical; src/structure/hull_spectrum.py, section C]
Maximise g(x) = s*smooth(x) - x + s/2 over x near e^s, where smooth(x) is the explicit formula with NZ zeros. The only fitted number is the mean of (prediction - actual) over the integer slopes n = 12..24, which absorbs the contribution of the zeros above the NZ-th.

| NZ | integer n = 10..24: correlation | mean(pred - actual), n = 12..24 | sd | non-integer s: number, range | correlation | error mean | error sd | max abs error | inside +-2.5 sd of the integer calibration |
|---|---|---|---|---|---|---|---|---|---|
| 500 | 0.989 | -0.091 | 0.025 | 42, 10.25 .. 23.75 (step 0.25) | 0.982 | -0.002 | 0.040 | 0.108 | 86 % |
| 2000 | 0.995 | -0.051 | 0.016 | 14, 10.5 .. 23.5 (step 0.5) | 0.992 | 0.007 | 0.021 | 0.039 | 93 % (13 of 14) |
| 2000, hull to 2e9 only | 0.991 (n = 10..19) | -0.052 | 0.016 | 30, 10.25 .. 19.75 (step 0.25) | 0.992 | 0.012 | 0.023 | 0.075 | 97 % (29 of 30) |

(units e^(s/2); spread of theta itself: sd 0.19; for NZ = 2000 and s >= 12 only: error sd 0.018, max 0.033.) The non-integer slopes are new data points not used to set the constant, but neighbouring s are correlated, so these are not 14 or 42 independent tests. The four errors at s >= 20 (s = 20.5, 21.5, 22.5, 23.5) are -0.033, 0.000, -0.003, -0.018.
With NZ = 500 the error at non-integer s is larger than the integer calibration suggests (0.040 against 0.025) and drifts with s; with NZ = 2000 the two agree to within a factor of 1.3 - 1.4.
**Consequence for the pre-registered predictions of C_SEQUENCE.md, Section 4:** the quoted intervals come from the NZ = 2000 integer calibration (sd 0.016); at non-integer slopes the error sd is 0.021 - 0.023 and 13 of 14 (resp. 29 of 30, overlapping sets) points fall inside such an interval. The point predictions stay as written (they were made before this test);
a more cautious reading of the interval is +-2.5*0.023*e^(n/2), that is about +-15 000 for n = 25 and +-25 000 for n = 26. The NZ = 500 intervals are too narrow and should be read about 1.6 times wider.

## 4. Where the maximum is [Numerical]
At the integer slopes n = 10..24 the predicted maximiser x* (NZ = 2000) and the true hull vertex p agree to (p - x*)/e^n between -4.8e-4 and +1.2e-2 (median about 2e-4); the predicted function evaluated at the true vertex is at most 0.020 e^(n/2) below its own maximum
(n = 10..24: 0.006, 0.002, 0.009, 0.007, 0.012, 0.020, 0.001, 0.001, 0.002, 0.018, 0.009, 0.001, 0.003, 0.002, 0.009). This is a weaker test than the value test, because the top of g is flat over a long stretch; it shows that the zeros also place the vertex correctly to about one part in 1000.

## 5. What this is and is not
* **Not new mathematics.** That the zeros govern the oscillation of pi(x) - li(x) is the explicit formula; that pi(x) enters H(s) linearly is trivial. What is added is a quantitative, parameter-free picture for this particular object (the hull of the prime graph, A232879), with amplitudes, phases and a test on new slopes.
* **Not a proof.** The step from the explicit formula to the *maximum* is a heuristic (Section 1) tested numerically. The zeros used are the computed ones (all on the critical line; verified by others to far larger height); nothing here proves or uses the Riemann hypothesis beyond that.
* **A remark on signs.** For real s the value theta(s) is negative at 6 % of the grid points (down to -0.42). For the integer slopes n = 3..24 all 22 values are positive; with a probability of positivity of about 0.94 (0.87 for s >= 18) this is not remarkable (about 0.26 if the values were independent).
* **Literature.** A search for the hull / support function of the prime graph together with zeta zeros found nothing (the hull of the prime graph: Pomerance 1979, McNew 2018, Kominers - Mrazovic - Pomerance - Sole 2026 for lines; the oscillation of the prime-counting function: Riemann, von Mangoldt, Rubinstein-Sarnak). A search cannot prove that nothing exists.
* **For c(n).** c(n) = c_hull(n) - delta(n). The first term is predicted by the zeros with an error of about 0.02 e^(n/2), i.e. about 3e-6 of its size at n = 24 (Section 3). The second, delta(n), is about 0.45*n*e^(n/3) and irregular; it is not determined by the first zeros.
  The model "zero-smooth part + random part" has since been tried (docs/PROFILE.md): the first 2000 zeros give the smooth part g_n, the rest is Gaussian noise of sd 0.0297 e^(n/2), and the resulting prime-free count profile reproduces the real profile (correlation 0.82 - 0.96) and puts the best line within 0.054 e^(n/2) of one of its three highest peaks for every n = 10..26. Whether this also explains why the real delta is smaller than in the random models (C_SEQUENCE.md 3.4) is still open.
* **A test that can fail - and was run (20 December 2026).** Section 4 of C_SEQUENCE.md predicted c_hull(25) = 3143625056 +- 10463 and c_hull(26) = 8186369378 +- 17251 (cautious readings +- 15000, +- 25000) before any computation. A counting sieve (src/search/profile_dump.c) gave c_hull(25) = 3143634039 (+8983, 2.15 sd) and c_hull(26) = 8186375345 (+5967, 0.86 sd), both inside the intervals, both confirmed by Lucy's algorithm (src/crosschecks/lucy_pi_check.py). A third prediction, written down on 20 December 2026 before the n = 27 scan (data/prediction_n27.txt): c_hull(27) = 21356566198 +- 28447; found 21356572033 (+5835, 0.5 sd; Lucy-confirmed). Three successes are evidence, not proof; the errors (0.034, 0.013, 0.008 e^(n/2)) are in line with the quoted 0.016 - 0.022. Details: PROFILE.md Sections 4 - 6.

## 6. Reproduce
```
gcc -O3 -o hull src/crosschecks/convex_hull.c -lm
./hull 2e9        # 40 s; vertices.txt (506 lines) = data/hull_vertices_2e9.txt
./hull 1.3e11     # about 32 min; vertices.txt (1521 lines) = data/hull_vertices_1.3e11.txt; also prints c_hull(1..24) and the McNew counts
python3 src/structure/hull_spectrum.py data/hull_vertices_1.3e11.txt 500 1.3e11 0.25     # about 4 min with scipy; NZ = 2000 (step 0.5): about 10 - 15 min; writes data/hull_theta_s.txt; zeros are cached in data/zeta_zeros_cache.txt
python3 src/structure/hull_spectrum.py                                                    # the same for the hull to 2e9, NZ = 500 (default)
python3 src/structure/hull_spectrum_figure.py data/hull_theta_s.txt docs/img/hull_spectrum.png 1.3e11   # figure (needs matplotlib)
```
Reference outputs: data/hull_spectrum_output_nz500_1.3e11.txt, data/hull_spectrum_output_nz2000_1.3e11.txt, data/hull_spectrum_output_nz500_2e9.txt, data/hull_spectrum_output_nz2000_2e9.txt.
