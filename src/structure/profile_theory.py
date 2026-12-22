#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""profile_theory - the count profile of lines of slope n predicted from the zeros of the Riemann zeta function alone (no prime is used).

usage: python3 src/structure/profile_theory.py [NMIN NMAX]          (default 10 28; about 2 minutes; needs numpy, scipy; the zeros are read from data/zeta_zeros_cache.txt)

Model (docs/PROFILE.md).  Write h(p) = n*pi(p) - p = g_n(p) + r(p) for primes p near e^n, where
  g_n(x) = n*smooth(x) - x + n/2,   smooth = explicit formula with the first NZ = 2000 zeta zeros (m = 1, 2, 3, 5, 6 terms),
  r(p)  = remainder, observed Gaussian (skewness ~ 0, excess kurtosis ~ 0) with sd  sigma = e^(n/2) * sqrt((ln(T/2 pi) + 1)/(pi T)),  T = gamma_NZ  (0.0297 e^(n/2));
the formula for sigma is the variance of the zeros above T (docs/PROFILE.md, Section 1).  The number m_n(c) of points on the line n*k - p_k = c is the local time of h at level c; its expectation is
  mu_n(c) = (1/phi(n)) * Integral f_sigma(c - g_n(x)) dx      for gcd(c, n) = 1   (0 otherwise)
(each coprime class mod n carries 1/phi(n) of the primes and  n / ln x = 1 near x = e^n).  The table prints, for each n, the highest peak of the profile mu_n smoothed over 5*phi(n) levels, and the peaks' positions relative to the known best intercept c(n)
(n <= 27: known values; n = 25, 26, 27 from counting scans, see docs/PROFILE.md), and for n >= 28 the predicted peaks.  This is a heuristic model compared with data, not a proof."""
import sys, os, math
import numpy as np
from math import gcd, exp, log, pi, sqrt
from scipy.special import expi
from scipy.interpolate import CubicSpline
from scipy.signal import fftconvolve

here = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(here))
G = np.array([float(t) for t in open(os.path.join(ROOT, "data", "zeta_zeros_cache.txt")).read().split()])[:2000]
RHO = 0.5 + 1j * G
MU = {1: 1, 2: -1, 3: -1, 5: -1, 6: 1}
FACT = [math.factorial(k) for k in range(12)]
HULL = [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371, 10578367, 27130829, 69814219, 180215047, 466362424, 1209473911, 3143634039, 8186375345, 21356572033]
CBEST = [-1, 1, 4, 11, 28, 71, 179, 429, 1061, 2603, 6497, 15967, 39825, 98899, 253574, 638591, 1621247, 4132129, 10566544, 27128411, 69801853, 180191043, 466343633, 1209439339, 3143446011, 8186308831, 21356506643]
ABEST = [2, 3, 4, 8, 8, 20, 12, 31, 25, 52, 27, 79, 50, 102, 93, 117, 121, 391, 141, 558, 587, 1069, 503, 2572, 1010, 3368, 2739]
T = G[-1]
SIGMA_COEF = sqrt((log(T / (2 * pi)) + 1) / (pi * T))      # sd of the remainder in units of e^(n/2): variance of the zeros above gamma_2000
MEAN_COEF = 0.9                                            # mean of the remainder is about -0.9 n (measured -0.5 n .. -1.1 n for n = 12..19); irrelevant at the scale of sigma
G_CACHE = G.copy()
def set_zeros(nz, more=None):
    """use only the first nz zeros (nz <= 2000), or, with `more` (array of further imaginary parts, e.g. from data/zeta_zeros_2001_10000.txt), up to len(G_CACHE) + len(more) zeros;
    resets RHO, T and SIGMA_COEF (the sd of the omitted zeros).  Used by nz_test.py: does the model improve when more zeros are put into g_n?"""
    global G, RHO, T, SIGMA_COEF
    allg = G_CACHE if more is None else np.concatenate([G_CACHE, np.asarray(more, dtype=float)])
    G = allg[:nz]; RHO = 0.5 + 1j * G; T = G[-1]
    SIGMA_COEF = sqrt((log(T / (2 * pi)) + 1) / (pi * T))

def Ei_asym(z):
    s = np.zeros_like(z)
    for k in range(11): s += FACT[k] / z ** k
    return np.exp(z) / z * s

def smooth_vec(xs, chunk=64):
    out = np.zeros(len(xs))
    for a in range(0, len(xs), chunk):
        x = xs[a:a + chunk]; L = np.log(x); tot = np.zeros(len(x))
        for m, mu in MU.items():
            tot += mu / m * expi(L / m)
            tot -= mu / m * 2.0 * Ei_asym(RHO[None, :] * L[:, None] / m).real.sum(axis=1)
        out[a:a + chunk] = tot
    return out

def g_on_grid(n):
    """spline of g_n on a window around e^n (half-width = 1.5 * sqrt(2 n e^n * 3 e^(n/2)), i.e. down to depth 4.5 e^(n/2))"""
    A = exp(n); en2 = exp(n / 2)
    Wd = 1.5 * sqrt(2 * n * A * 3 * en2)
    spacing = 2 * math.pi * A / G[-1] / 6.0                # 6 points per wavelength of the highest zero used
    xs = np.arange(A - Wd, A + Wd + spacing, spacing)
    return xs, n * smooth_vec(xs) - xs + n / 2.0

def mu_profile(n, sigma_coef=None, mean_coef=MEAN_COEF, fine=600000):
    """integer levels c, mu_n(c), g_max, phi(n)"""
    sigma_coef = SIGMA_COEF if sigma_coef is None else sigma_coef
    xs, gx = g_on_grid(n)
    cs = CubicSpline(xs, gx)
    xf = np.linspace(xs[0], xs[-1], fine); gf = cs(xf); dx = xf[1] - xf[0]
    gmax = gf.max(); en2 = exp(n / 2); sig = sigma_coef * en2; mr = -mean_coef * n
    lo = math.floor(gmax - 5.0 * en2); hi = math.ceil(gmax + 4 * sig)
    phi = sum(1 for r in range(1, n + 1) if gcd(r, n) == 1)
    edges = np.arange(lo - 8 * sig, hi + 8 * sig + 2, 1.0)
    H, _ = np.histogram(gf, bins=edges); H = H * dx                  # Lebesgue measure of {x : g(x) in the unit bin}
    kk = np.arange(-int(8 * sig), int(8 * sig) + 1)
    f = np.exp(-0.5 * ((kk - mr) / sig) ** 2); f /= f.sum()         # density of the remainder on the integers
    cv = fftconvolve(H, f, mode="same")
    centres = edges[:-1] + 0.5
    levels = np.arange(int(lo), int(hi) + 1)
    muc = np.interp(levels, centres, cv) / phi
    adm = np.array([gcd(int(c), n) == 1 for c in levels])
    return levels, np.where(adm, muc, 0.0), gmax, phi

def ridge(n, **kw):
    lev, mu, gmax, phi = mu_profile(n, **kw)
    adm = mu > 0; w = 5 * phi; lv = lev[adm]; mv = mu[adm]
    ms = np.convolve(mv, np.ones(w) / w, mode="same")
    pk = [i for i in range(w, len(ms) - w) if ms[i] == ms[i - w:i + w + 1].max()]
    pk.sort(key=lambda i: -ms[i])
    return lv, ms, pk, gmax, phi

if __name__ == "__main__":
    a, b = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (10, 28)
    print("sigma = %.4f e^(n/2) (zeros above gamma_2000 = %.1f)" % (SIGMA_COEF, T))
    print("  n  phi | model: highest ridge peak c_model, height | known c(n)   c_model - c(n)  in e^(n/2) | a(n)   a/mu_max   mu(c(n))/mu_max | nearest top-3 peak: rank, (c_peak - c(n)), in e^(n/2) | next peaks (c - c_model, height)")
    for n in range(a, b + 1):
        lv, ms, pk, gmax, phi = ridge(n); j = pk[0]; en2 = exp(n / 2)
        nxt = ", ".join("(%+d, %.0f)" % (lv[i] - lv[j], ms[i]) for i in pk[1:3])
        if n <= len(CBEST):
            c = CBEST[n - 1]; k = int(np.argmin(abs(lv - c)))
            top3 = pk[:3]; jn = min(top3, key=lambda i: abs(lv[i] - c)); rank = top3.index(jn) + 1
            print("%3d %3d | %d  %7.1f | %d  %+7d  %+.3f | %5d  %.2f  %.2f | nearest of top 3 peaks: #%d, %+d (%+.3f) | %s" % (n, phi, lv[j], ms[j], c, lv[j] - c, (lv[j] - c) / en2, ABEST[n - 1], ABEST[n - 1] / ms[j], ms[k] / ms[j], rank, lv[jn] - c, (lv[jn] - c) / en2, nxt))
        else:
            print("%3d %3d | %d  %7.1f | (not computed)  g_max = %.0f | %s" % (n, phi, lv[j], ms[j], gmax, nxt))
