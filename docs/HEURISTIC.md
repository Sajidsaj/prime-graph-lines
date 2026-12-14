# Why the best lines sit near x = e^n, and how long they are (heuristic, not a proof)

Write D(x) = pi(x) - li(x). A point of the line prime(k) = n*k - c is a prime x with pi(x) = (x + c)/n,
i.e. D(x) = -h(x) where h(x) = li(x) - (x + c)/n.  h is concave, h'(x) = 1/ln x - 1/n, so h is largest at x0 = e^n, and near x0

    h(x) ~ h(x0) - (x - x0)^2 / (2 n^2 x0).

A hit needs D(x) to cancel h(x). The size of D is about sqrt(x / ln x) (Cramer-type model; under RH |D(x)| < sqrt(x) ln x / (8 pi)).

* **Where hits are possible at all.** |h(x)| must not exceed the size of D, which allows |x - x0| up to about n^(3/4) * x0^(3/4)
  (this is only an outer limit: the line has to be tangent to the curve li at its top, and far from x0 the curve crosses the line steeply).
* **Where the bulk of a long line is.** FINDINGS.md Section 5 balances the parabolic drift of the walk W_n(k) = n*k - p_k against its random
  fluctuation: they are equal at j = M = e^(2n/3) steps from the peak index, which is a span of about n * e^(2n/3) in x. This is much smaller than the outer limit n^(3/4) e^(3n/4).
* **Arithmetic.** All points of a line are primes in the residue class -c mod n (Proposition 1 of FINDINGS.md), which gives the factor 1/phi(n) in the numerical fit a(n) ~ K e^(n/3) / phi(n).

Numerical check (data/results.csv, exact lines for n = 8..24, lower-bound lines for n = 25, 26; span = last prime - first prime of the best line):

* span / (n * e^(2n/3)) lies between 0.73 and 3.36 for n = 8..26 (mean 1.71), with no trend (least-squares slope of the logarithm: +0.015 per unit n).
  So the best line has span about 1.7 * n * e^(2n/3).
* span / (n^(3/4) * e^(3n/4)) lies between 0.34 and 1.95 but **decreases** with n (slope of the logarithm: -0.053 per unit n). The outer limit above is real but is not the scale of the best lines.
* The search bound 4*e^n is larger than the span of the best line by a factor of 5 to 14 for n <= 14 and 41 to 540 for n >= 15
  (on average about 2.3 * e^(n/3) / n). This makes a better line beyond the bound unlikely, but it does not prove that none exists
  (for n >= 5 the bound is part of the definition; see PROOFS.md T5 and FAQ.md).
