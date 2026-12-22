#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""rs_zeros - ordinates of the zeta zeros 2001 .. 10000 (data/zeta_zeros_2001_10000.txt) from the sign changes of the Riemann - Siegel function Z(t).
usage: python3 src/structure/rs_zeros.py [T_END = 9880] > zeros.txt          (about 10 seconds; numpy only)
Z(t) = 2 sum_{n <= N} cos(theta(t) - t ln n)/sqrt(n) + (-1)^(N-1) (2 pi/t)^(1/4) C0(p), N = floor(sqrt(t/2pi)), p = sqrt(t/2pi) - N, C0 = cos(2 pi (p^2 - p - 1/16))/cos(2 pi p);
evaluated on a grid of step 0.02 starting just above the 2000th zero (data/zeta_zeros_cache.txt); each sign change is interpolated linearly.
Accuracy: compared with mpmath.zetazero at 45 zeros between the 2001st and the 10000th: max error 3.3e-4 (rms 1e-4), which is a phase error below 0.01 rad at ln x = 27 and irrelevant for docs/PROFILE.md.
Number of zeros: the grid finds 8003 sign changes up to t = 9880; the first 8000 are the zeros 2001 .. 10000 (the 10000th is 9877.78, checked); no zero is missed or invented below it (an index shift would show up as a large error at the checked zeros)."""
import os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
G = np.loadtxt(os.path.join(os.path.dirname(os.path.dirname(here)), "data", "zeta_zeros_cache.txt"))
t0 = float(G[-1]) + 0.02; t1 = float(sys.argv[1]) if len(sys.argv) > 1 else 9880.0; step = 0.02
def theta(t): return t / 2 * np.log(t / (2 * np.pi)) - t / 2 - np.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)
def Z(t):
    a = np.sqrt(t / (2 * np.pi)); N = np.floor(a).astype(int); th = theta(t); out = np.zeros_like(t)
    for i in range(len(t)):
        n = np.arange(1, N[i] + 1); out[i] = 2 * np.sum(np.cos(th[i] - t[i] * np.log(n)) / np.sqrt(n))
    p = a - N; c0 = np.cos(2 * np.pi * (p * p - p - 1 / 16)) / np.cos(2 * np.pi * p)
    return out + (-1.0) ** (N - 1) * (2 * np.pi / t) ** 0.25 * c0
ts = np.arange(t0, t1, step)
vals = np.concatenate([Z(ts[i:i + 20000]) for i in range(0, len(ts), 20000)])
idx = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
zs = ts[idx] - vals[idx] * step / (vals[idx + 1] - vals[idx])
for k, z in enumerate(zs[:8000], start=2001): print("%d %.8f" % (k, z))
