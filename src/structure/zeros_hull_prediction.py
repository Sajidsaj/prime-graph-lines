#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""zeros_hull_prediction - predict the support intercept c_hull(n) = max_k (n*k - prime(k)) from the zeros of the Riemann zeta function.

usage: python3 src/structure/zeros_hull_prediction.py [NZ]        NZ = number of zeta zeros used (default 500; about 1 min with scipy, 9 min without; NZ = 2000 about 10 min with scipy)

Idea (explicit formula, Riemann-von Mangoldt):  pi(x) = sum_m mu(m)/m * [ li(x^(1/m)) - sum_rho li(x^(rho/m)) ] + (tiny terms).
For a prime p, n*pi(p) - p = n*smooth(p) + n/2 - p  (+ the part of pi coming from zeros above the NZ-th, which is not resolved here).
c_hull(n) is the maximum of this over p near e^n.  The program maximises  n*smooth(x) - x + n/2  over a fine grid of real x around e^n and compares with the
true c_hull(n) (n <= 24, the table of docs/PROOFS.md), in the units  theta(n) = (c_hull(n) - (n*R(e^n) - e^n)) / e^(n/2).
The table itself has no fitted parameter: only the zeros of zeta, R(x), li(x).  The PREDICTION lines add one calibration constant, the mean of (pred - actual)
over n = 12..24, and quote +- 2.5 standard deviations of that difference; they refer to n = 25 and 26, for which no hull run exists yet.
This is a numerical test of a theorem-based formula (the explicit formula), not a proof that the maximum is attained where the program says."""
import sys, math
import numpy as np, mpmath as mp
try:
    from scipy.special import expi as _expi
except ImportError:
    _expi = None
mp.mp.dps = 30
NZ = int(sys.argv[1]) if len(sys.argv) > 1 else 500
G = np.array([float(mp.zetazero(k).imag) for k in range(1, NZ + 1)])
HULL = [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371,
        10578367, 27130829, 69814219, 180215047, 466362424, 1209473911]
MU = {1: 1, 2: -1, 3: -1, 5: -1, 6: 1}                 # squarefree m <= 6 (m = 7 and beyond are below 1e-3 e^(n/2) for n <= 26)
RHO = 0.5 + 1j * G
FACT = [math.factorial(k) for k in range(12)]
def li_real(y):                                       # li(y) for real y > 1
    return float(_expi(math.log(y))) if _expi else float(mp.li(mp.mpf(y)))
def Ei_asym(z):                                       # Ei(z) ~ e^z/z * sum k!/z^k,  |z| >= 14 (the smallest |rho*log(x)/m| used is about 42)
    s = np.zeros_like(z); t = np.ones_like(z)
    for k in range(11): s += FACT[k] / z ** k
    return np.exp(z) / z * s
def smooth(x):
    L = math.log(x); tot = 0.0
    for m, mu in MU.items():
        if x ** (1.0 / m) < 2: continue
        tot += mu / m * li_real(x ** (1.0 / m))
        tot -= mu / m * 2.0 * Ei_asym(RHO * L / m).real.sum()
    return tot
rows = []
print(" n   c_hull(n)   theta_actual  theta_pred   pred-actual")
for n in range(3, 27):
    A = math.exp(n)
    gR = n * float(mp.riemannr(mp.mpf(A))) - A       # n*R(e^n) - e^n
    w = min(0.25, 3.0 * math.sqrt(2 * n * math.exp(-n / 2)))           # relative half-width of the window around e^n
    sp = 0.2 * 2 * math.pi / G[-1]                                      # grid spacing = 1/5 of the shortest wavelength
    xs = A * (1 + np.arange(-w, w + sp / 2, sp))
    f = np.array([n * smooth(x) - x for x in xs])
    i = int(f.argmax()); xs2 = xs[i] + A * np.arange(-sp, sp + sp / 40, sp / 20)
    best = max(n * smooth(x) - x for x in xs2) + n / 2.0
    th = (best - gR) / math.exp(n / 2)
    if n <= 24:
        ta = (HULL[n - 1] - gR) / math.exp(n / 2); rows.append((n, ta, th))
        print("%2d %12d %10.3f %10.3f %10.3f" % (n, HULL[n - 1], ta, th, th - ta), flush=True)
    else:
        rows.append((n, None, th)); print("%2d   (no table)   %10s %10.3f   gR = %.0f" % (n, "-", th, gR), flush=True)
done = [r for r in rows if r[1] is not None]
a = np.array([r[1] for r in done]); b = np.array([r[2] for r in done])
d = (b - a)[9:]                                        # n >= 12
print("\ncorrelation(theta_actual, theta_pred): n = 3..24: %.3f   n = 10..24: %.3f" % (np.corrcoef(a, b)[0, 1], np.corrcoef(a[7:], b[7:])[0, 1]))
print("n = 12..24: mean(pred - actual) = %.3f (the unresolved zeros above the %d-th add a positive excess to the true maximum), sd = %.3f; spread of theta_actual: sd %.3f" % (d.mean(), NZ, d.std(), a[7:].std()))
bias, sd = d.mean(), d.std()
for n, _, th in rows:
    if n >= 25:
        A = math.exp(n); gR = n * float(mp.riemannr(mp.mpf(A))) - A
        est = gR + (th - bias) * math.exp(n / 2); tol = 2.5 * sd * math.exp(n / 2)
        print("PREDICTION n = %d: c_hull(%d) = %.0f +- %.0f   (theta = %.3f; n*R(e^n) - e^n = %.0f)" % (n, n, est, tol, th - bias, gR))
