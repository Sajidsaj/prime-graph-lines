#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""profile_residual - test of the model of docs/PROFILE.md against the real primes (n <= 19; the primes up to 4 e^n are sieved here).

usage: python3 src/structure/profile_residual.py N [N ...]        e.g.  python3 src/structure/profile_residual.py 12 14 16 18      (each n: a few seconds to 20 s; numpy, scipy)
For each n it prints
  (1) the remainder  r(p) = h(p) - g_n(p)  over the primes of a window around e^n: mean, sd (in units of e^(n/2)), skewness, excess kurtosis;
  (2) the real count profile m(c), c in [c_hull - 3 e^(n/2), c_hull], against two predictions: (a) 'empirical': n * sum over primes p = -c (mod n) of fhat(c - g_n(p)) with fhat the observed density of r;
      (b) 'prime-free' mu_n(c) of profile_theory.py (zeros only);  correlations, means, and the position of the smoothed maxima."""
import sys, os
import numpy as np
from math import gcd, exp, sqrt
from scipy.interpolate import CubicSpline
from scipy.signal import fftconvolve
import profile_theory as PT

def primes_upto(N):
    nh = (N - 1) // 2; s = np.ones(nh, dtype=np.bool_)
    for i in range((int(N ** 0.5) - 3) // 2 + 1):
        if s[i]:
            p = 2 * i + 3; s[(p * p - 3) // 2::p] = False
    return np.concatenate((np.array([2], dtype=np.int64), 2 * np.nonzero(s)[0].astype(np.int64) + 3))

def run(n):
    A = exp(n); en2 = exp(n / 2)
    P = primes_upto(int(4 * A)); K = np.arange(1, len(P) + 1, dtype=np.int64); h = n * K - P
    phi = sum(1 for r in range(1, n + 1) if gcd(r, n) == 1); cH = PT.HULL[n - 1]
    xs, gx = PT.g_on_grid(n); cs = CubicSpline(xs, gx)
    lo_i = np.searchsorted(P, xs[0]); hi_i = np.searchsorted(P, xs[-1])
    Pw = P[lo_i:hi_i]; gp = cs(Pw.astype(float)); r = h[lo_i:hi_i].astype(float) - gp; sd = r.std()
    print("n=%d: %d primes in the window; r(p) = h(p) - g_n(p): mean %.4f e^(n/2), sd %.4f e^(n/2) (theory %.4f), skewness %.2f, excess kurtosis %.2f" % (
        n, len(Pw), r.mean() / en2, sd / en2, PT.SIGMA_COEF, ((r - r.mean()) ** 3).mean() / sd ** 3, ((r - r.mean()) ** 4).mean() / sd ** 4 - 3))
    D = int(3.0 * en2); levels = np.arange(cH - D, cH + 1)
    real = np.bincount((h[h >= cH - D] - (cH - D)).astype(np.int64), minlength=D + 1).astype(float)
    adm = np.array([gcd(int(c), n) == 1 for c in levels])
    # (a) empirical density of r
    edges = np.arange(r.min() - 5 * n, r.max() + 5 * n, 1.0)
    fh, _ = np.histogram(r, bins=np.append(edges, edges[-1] + 1.0)); fh = fh.astype(float)
    ker = np.exp(-0.5 * (np.arange(-4 * n, 4 * n + 1) / (0.75 * n)) ** 2); ker /= ker.sum()
    fh = np.convolve(fh, ker, mode="same"); fh /= fh.sum()
    q = Pw % n; gmin = int(np.floor(gp.min())); gmax = int(np.ceil(gp.max())); mod_e = np.zeros(len(levels))
    for qq in range(n):
        if gcd(qq, n) != 1: continue
        m = q == qq
        if not m.any(): continue
        Hq, _ = np.histogram(gp[m], bins=np.arange(gmin, gmax + 2, 1.0)); cv = fftconvolve(Hq.astype(float), fh, mode="full")
        for j, c in enumerate(levels):
            if (-int(c)) % n != qq: continue
            i = int(round(c - gmin - edges[0] - 1.0))
            if 0 <= i < len(cv): mod_e[j] = n * cv[i]
    # (b) prime-free
    lev2, mu2, gm, _ = PT.mu_profile(n); mod_t = np.interp(levels, lev2, mu2)
    w = 5 * phi; k1 = np.ones(w) / w
    for name, mod in (("empirical density of r", mod_e), ("prime-free (zeros only)", mod_t)):
        a = adm
        rs = np.convolve(real[a], k1, mode="same"); ms = np.convolve(mod[a], k1, mode="same")
        jr = int(np.argmax(rs[w:-w])) + w; jm = int(np.argmax(ms[w:-w])) + w; lv = levels[a]
        print("   %-26s correlation level by level %.3f (smoothed over %d levels: %.3f);  mean real %.2f, mean model %.2f;  smoothed maximum: real depth %d, model depth %d (c_hull - c)" % (
            name, np.corrcoef(real[a], mod[a])[0, 1], w, np.corrcoef(rs[w:-w], ms[w:-w])[0, 1], real[a].mean(), mod[a].mean(), cH - lv[jr], cH - lv[jm]))
    j = int(np.argmax(np.where(adm, real, -1)))
    print("   real a(n) = %d at c = %d (depth %d);  prime-free model at that c: mu = %.1f (smoothed), highest model peak %.1f" % (
        real[j], levels[j], cH - levels[j], np.convolve(mod_t[adm], k1, mode="same")[int(np.argmin(abs(levels[adm] - levels[j])))], np.convolve(mod_t[adm], k1, mode="same").max()))

if __name__ == "__main__":
    for a in sys.argv[1:]: run(int(a))
