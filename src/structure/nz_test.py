#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""nz_test - does the prime-free model of docs/PROFILE.md get closer to the real count profile when more zeros of zeta are put into g_n?
(If the over-dispersion of the real counts around the model is caused by the zeros above the NZ-th, the agreement must improve with NZ.)

usage: python3 src/structure/nz_test.py N SCAN_FILE[.gz] NZ [NZ ...] [--more data/zeta_zeros_2001_10000.txt]
SCAN_FILE: output of src/search/profile_dump.c (data/profile_scans/profile_n25.txt.gz, ...).  NZ <= 2000 uses the cache of 2000 zeros; NZ > 2000 needs --more.
For each NZ: sd of the omitted zeros (sigma), level-by-level correlation of real counts and model on [c_hull - 3 e^(n/2), c_hull] (admissible levels),
the same after smoothing over 5 phi(n) levels, the excess dispersion  D = mean((m - mu)^2 / mu)  (Poisson noise would give 1), the model's highest ridge peak and its distance to the real smoothed maximum."""
import os, sys, gzip
from math import gcd, exp
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import profile_theory as PT
args = sys.argv[1:]; more = None
if "--more" in args:
    i = args.index("--more"); more = np.loadtxt(args[i + 1])[:, -1]; del args[i:i + 2]
n = int(args[0]); fn = args[1]; NZS = [int(a) for a in args[2:]]
chull = int((gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)).readline().split()[1]); en2 = exp(n / 2)
d = np.loadtxt(fn, skiprows=1, dtype=np.int64); c = d[:, 0]; m = d[:, 1]
levels = np.arange(chull - int(3 * en2), chull + 1)
real = np.zeros(len(levels)); idx = c - levels[0]; ok = (idx >= 0) & (idx < len(levels)); real[idx[ok]] = m[ok]
adm = np.array([gcd(int(x), n) == 1 for x in levels]); phi = sum(1 for r in range(1, n + 1) if gcd(r, n) == 1); w = 5 * phi
k1 = np.ones(w) / w; rs = np.convolve(real[adm], k1, mode="same"); L = levels[adm]
jr = int(np.argmax(rs[w:-w])) + w
print("n = %d, c_hull = %d, real smoothed maximum %.1f at c = %d (depth %.3f e^(n/2)); %d admissible levels" % (n, chull, rs[jr], L[jr], (chull - L[jr]) / en2, adm.sum()))
print("   NZ | gamma_NZ |  sigma/e^(n/2) | corr (levels) | corr (smoothed %d) | D = mean((m-mu)^2/mu) | model top peak: mu, c - c_real_max (units e^(n/2))" % w)
for nz in NZS:
    PT.set_zeros(nz, more)
    lv, mu = PT.mu_profile(n)[:2]
    mod = np.interp(levels, lv, mu); ms = np.convolve(mod[adm], k1, mode="same")
    a = adm & (mod > 0.05 * mod[adm].max())
    cor = np.corrcoef(real[adm], mod[adm])[0, 1]; cs = np.corrcoef(rs[w:-w], ms[w:-w])[0, 1]
    D = np.mean((real[a] - mod[a]) ** 2 / mod[a])
    jm = int(np.argmax(ms[w:-w])) + w
    print("%5d | %8.1f | %.4f | %.4f | %.4f | %.2f | %.1f at %+d (%+.3f)" % (nz, PT.G[-1], PT.SIGMA_COEF, cor, cs, D, ms[jm], L[jm] - L[jr], (L[jm] - L[jr]) / en2), flush=True)
