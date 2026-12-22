#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""nz_hull_test - does the zeros-only prediction of c_hull(n) = max_p (n*pi(p) - p) get sharper with more zeros?
usage: python3 src/structure/nz_hull_test.py [NMIN NMAX] [--more data/zeta_zeros_2001_10000.txt] [--nz 5000,10000]    default NMIN NMAX = 12 27
For NZ in (500, 1000, 2000, 5000, 10000): g_max(n) = max_x g_n(x) (fine grid), d(n) = (c_hull(n) - g_max(n)) / e^(n/2) for the known values (profile_theory.HULL, n <= 27);
prints the mean (the calibration constant: contribution of the omitted zeros to the maximum) and the sd of d over n (the error of the prediction in units of e^(n/2); 0.016 for NZ = 2000, n = 12..24)."""
import os, sys
from math import exp
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import profile_theory as PT
args = sys.argv[1:]; more = None
if "--more" in args:
    i = args.index("--more"); more = np.loadtxt(args[i + 1])[:, -1]; del args[i:i + 2]
NZS = (500, 1000, 2000, 5000, 10000)
if "--nz" in args:
    i = args.index("--nz"); NZS = tuple(int(x) for x in args[i + 1].split(",")); del args[i:i + 2]
a, b = (int(args[0]), int(args[1])) if len(args) >= 2 else (12, 27)
print("NZ | sigma | mean d | sd d | (n = %d..%d) | d(n) for n = 25, 26, 27 (the 'blind' ones for NZ = 2000)" % (a, b))
for nz in NZS:
    if nz > 2000 and more is None: continue
    PT.set_zeros(nz, more); d = []
    for n in range(a, b + 1):
        xs, gx = PT.g_on_grid(n); i = int(np.argmax(gx)); sp = xs[1] - xs[0]
        xf = xs[i] + np.arange(-3 * sp, 3 * sp, sp / 200.0)
        gmax = (n * PT.smooth_vec(xf) - xf + n / 2.0).max()
        d.append((PT.HULL[n - 1] - gmax) / exp(n / 2))
    d = np.array(d)
    print("%5d | %.4f | %.4f | %.4f | %s" % (nz, PT.SIGMA_COEF, d.mean(), d.std(ddof=1), " ".join("%.4f" % x for x in d[-3:])), flush=True)
