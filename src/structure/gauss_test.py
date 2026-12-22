#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""gauss_test - is the remainder r(p) = n*pi(p) - p - g_n(p) Gaussian with sd 0.0297 e^(n/2), and is it stationary over the window?  (docs/PROFILE.md, Section 1.1)

usage: python3 src/structure/gauss_test.py WINDOW_DUMP_BINARY N [N ...]        e.g. gcc -O3 -o window_dump src/search/window_dump.c -lm; python3 src/structure/gauss_test.py ./window_dump 20 21 22
For each n: the window of profile_theory.g_on_grid (depth 4.5 e^(n/2) below the top of the hill), every STRIDE-th prime (STRIDE chosen for about 1.5 million samples), r in units of e^(n/2):
mean, sd, skewness, excess kurtosis, the fractions beyond 2 and 3 sd (Gaussian: 4.55 %, 0.27 %), and the sd and mean in 5 consecutive sub-windows (stationarity).
Needs numpy, scipy; the first run of a large n takes a few minutes (sieve)."""
import os, sys, subprocess
from math import exp, log, erfc, sqrt
import numpy as np
from scipy.interpolate import CubicSpline
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import profile_theory as PT
WD = sys.argv[1]
print("theory: sigma = %.4f e^(n/2)   (Gaussian: beyond 2 sd %.2f %%, beyond 3 sd %.2f %%)" % (PT.SIGMA_COEF, 100 * erfc(2 / sqrt(2)), 100 * erfc(3 / sqrt(2))))
print("  n | samples | mean/e^(n/2) | sd/e^(n/2) | skew | ex.kurt | >2sd % | >3sd % | sd in 5 sub-windows (units e^(n/2)) | mean in 5 sub-windows")
for n in [int(a) for a in sys.argv[2:]]:
    A = exp(n); en2 = exp(n / 2)
    xs, gx = PT.g_on_grid(n); cs = CubicSpline(xs, gx)
    flo, fhi = xs[0] / A, xs[-1] / A
    npr = (xs[-1] - xs[0]) / n                      # about (span / ln x) primes
    stride = max(1, int(npr / 1.5e6)) | 1
    out = subprocess.run([WD, str(n), "%.9f" % flo, "%.9f" % fhi, str(stride)], capture_output=True, check=True).stdout
    d = np.frombuffer(out, dtype=np.int64).reshape(-1, 2); p = d[:, 0]; k = d[:, 1]
    r = (n * k - p).astype(float) - cs(p.astype(float))
    m, s = r.mean(), r.std(); z = (r - m) / s
    sk = (z ** 3).mean(); ku = (z ** 4).mean() - 3
    parts = np.array_split(np.arange(len(r)), 5)
    print("%3d | %7d | %+.4f | %.4f | %+.2f | %+.2f | %.2f | %.2f | %s | %s" % (n, len(r), m / en2, s / en2, sk, ku, 100 * (abs(z) > 2).mean(), 100 * (abs(z) > 3).mean(),
          " ".join("%.4f" % (r[i].std() / en2) for i in parts), " ".join("%+.4f" % (r[i].mean() / en2) for i in parts)), flush=True)
