#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""hull_spectrum - do the zeros of the Riemann zeta function show up in the support function of the prime number graph?

usage: python3 src/structure/hull_spectrum.py [VERTEX_FILE] [NZ] [LIMIT] [STEP]          STEP = spacing of the non-integer test slopes in section C (default 0.25)
       default VERTEX_FILE = data/hull_vertices_2e9.txt  (lines "k p": the 506 hull vertices of all primes <= 2e9; made by `./hull 2e9`, see src/crosschecks/convex_hull.c; LIMIT = 2e9)
       for the run to 1.3e11:  python3 src/structure/hull_spectrum.py data/hull_vertices_1.3e11.txt 500 1.3e11
       NZ = number of zeta zeros for the nonlinear prediction (default 500; about 3 min); zeros are cached in data/zeta_zeros_cache.txt

Support function for REAL slope s:  H(s) = max_k (s*k - prime(k)) = max over hull vertices.  For s <= ln(LIMIT) - 1.5 it is rigorous (Rosser-Schoenfeld argument of PROOFS.md,
used here for real s without a separate proof).  theta(s) = (H(s) - (s*R(e^s) - e^s)) / e^(s/2).
Sections:
 A  theta(s) on a fine grid of real s;  the linear ("coherent") part of the explicit formula  C(s) = -2 * sum_{gamma_j > 0} Re( e^(i*gamma_j*s) / rho_j )  and its correlation with theta.
 B  Fourier analysis in s: periodogram of theta(s); least squares fit on cos/sin at the KNOWN frequencies gamma_1..gamma_J; comparison with the predicted coefficients.
 C  nonlinear prediction (maximise n*smooth(x) - x + n/2 over x, as in zeros_hull_prediction.py) at NON-integer slopes s = 10.25, 10.5, ... : new points, bias calibrated on the integers only.
 D  location of the hull vertex: the predicted function evaluated at the true vertex prime, compared with its maximum.
Numerical study of a formula that is a theorem (the explicit formula); no new theorem is claimed."""
import sys, os, math, time
import numpy as np, mpmath as mp
try:
    from scipy.special import expi as _expi
except ImportError:
    _expi = None
mp.mp.dps = 25
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here))
VF = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "data", "hull_vertices_2e9.txt")
NZ = int(sys.argv[2]) if len(sys.argv) > 2 else 500
CACHE = os.path.join(root, "data", "zeta_zeros_cache.txt")
LIMIT = float(sys.argv[3]) if len(sys.argv) > 3 else 2e9      # the LIMIT of the run that produced the vertex file: ./hull LIMIT
SMAX = math.log(LIMIT) - 1.5

def zeros(nz):
    g = []
    if os.path.exists(CACHE):
        g = [float(t) for t in open(CACHE).read().split()]
    if len(g) < nz:
        for k in range(len(g) + 1, nz + 1): g.append(float(mp.zetazero(k).imag))
        try:
            open(CACHE, "w").write("\n".join("%.12f" % t for t in g) + "\n")
        except OSError: pass
    return np.array(g[:nz])
G = zeros(NZ); RHO = 0.5 + 1j * G
V = np.loadtxt(VF, dtype=np.int64); K = V[:, 0].astype(float); P = V[:, 1].astype(float)
ZK = [float(mp.zeta(k + 1)) for k in range(1, 200)]
def Rfun(x):                                           # Riemann's R(x) by the Gram series (all terms positive)
    L = math.log(x); tot = 1.0; term = 1.0
    for k in range(1, 199):
        term *= L / k; tot += term / (k * ZK[k - 1])
        if k > L and term / k < 1e-17 * tot: break
    return tot
def Hs(s): return float(np.max(s * K - P))
def theta_actual(s): return (Hs(s) - (s * Rfun(math.exp(s)) - math.exp(s))) / math.exp(s / 2)
def C_lin(s, nz):
    z = np.exp(1j * np.outer(s, G[:nz])) / RHO[:nz]
    return -2.0 * np.real(z.sum(axis=1))
print("hull vertices: %d (LIMIT %.3g), rigorous for s <= %.3f;  %d zeta zeros, gamma_1 = %.6f, gamma_%d = %.3f" % (len(K), LIMIT, SMAX, NZ, G[0], NZ, G[-1]))

# ---------------------------------------------------------------- A
S0 = 10.0
sg = np.arange(S0, SMAX, 0.004); th = np.array([theta_actual(s) for s in sg])
print("\n== A. theta(s), real s in [%.0f, %.2f], %d grid points" % (S0, SMAX, len(sg)))
print("theta: mean %.3f  sd %.3f  min %.3f  max %.3f" % (th.mean(), th.std(), th.min(), th.max()))
try:
    np.savetxt(os.path.join(root, "data", "hull_theta_s.txt"), np.column_stack([sg, th]), fmt="%.4f", header="s theta(s)  (grid step 0.004; theta = (H(s) - (s R(e^s) - e^s))/e^(s/2))")
except OSError: pass
print("linear part C(s) = -2 sum Re(e^(i gamma s)/rho) with the first J zeros:  correlation with theta, and sd of theta - C")
for nz in (1, 2, 3, 5, 8, 12, 20, 50, NZ):
    c = C_lin(sg, nz); print("  J = %4d   corr = %.3f   mean(theta - C) = %.3f  sd(theta - C) = %.3f" % (nz, np.corrcoef(th, c)[0, 1], (th - c).mean(), (th - c).std()))
print("same with a scale-dependent cut: only zeros with gamma <= kappa * e^(s/4) (these stay in phase over the window of the maximum):")
for kappa in (1.0, 2.0, 4.0):
    c = np.zeros_like(sg)
    for i, s in enumerate(sg):
        m = G <= kappa * math.exp(s / 4)
        if m.any(): c[i] = -2.0 * np.real((np.exp(1j * G[m] * s) / RHO[m]).sum())
    print("  kappa = %.0f   corr = %.3f   mean(theta - C) = %.3f  sd(theta - C) = %.3f" % (kappa, np.corrcoef(th, c)[0, 1], (th - c).mean(), (th - c).std()))

# ---------------------------------------------------------------- B
print("\n== B. Fourier analysis of theta(s) - mean, s in [%.0f, %.2f]" % (S0, SMAX))
y = th - th.mean(); win = np.hanning(len(sg)); yw = y * win
om = np.arange(0.5, 60.0, 0.01)
amp = np.array([abs(np.sum(yw * np.exp(-1j * w * sg))) * 2 / np.sum(win) for w in om])
print("largest peaks of the amplitude spectrum (Hann window; resolution about %.2f), nearest zero gamma_j:" % (4 * math.pi / (SMAX - S0)))
pk = [i for i in range(1, len(om) - 1) if amp[i] > amp[i - 1] and amp[i] >= amp[i + 1]]
pk.sort(key=lambda i: -amp[i])
shown = []
for i in pk:
    if any(abs(om[i] - om[j]) < 1.0 for j in shown): continue
    shown.append(i)
    if len(shown) == 10: break
for i in shown:
    j = int(np.argmin(abs(G - om[i]))); print("  omega = %6.2f  amplitude %.3f     nearest zero gamma_%d = %.2f  (distance %.2f)" % (om[i], amp[i], j + 1, G[j], abs(om[i] - G[j])))
base = np.median(amp[(om > 8) & (om < 60)]); print("median amplitude over omega in (8, 60): %.3f" % base)
print("amplitude of the spectrum AT the zeros (window as above) and at midpoints between consecutive zeros:")
for j in range(8):
    a_at = abs(np.sum(yw * np.exp(-1j * G[j] * sg))) * 2 / np.sum(win)
    mid = 0.5 * (G[j] + G[j + 1]); a_mid = abs(np.sum(yw * np.exp(-1j * mid * sg))) * 2 / np.sum(win)
    print("  gamma_%d = %6.3f  amplitude at zero %.3f   at midpoint to next zero (omega = %.2f) %.3f   predicted 2/|rho| = %.3f" % (j + 1, G[j], a_at, mid, a_mid, 2 / abs(RHO[j])))
J = 6
X = np.column_stack([np.ones_like(sg)] + [f(G[j] * sg) for j in range(J) for f in (np.cos, np.sin)])
coef, *_ = np.linalg.lstsq(X, th, rcond=None)
print("least squares fit of theta(s) on 1, cos(gamma_j s), sin(gamma_j s), j = 1..%d (frequencies fixed to the zeros), versus the explicit-formula coefficients" % J)
print("  constant = %.3f   (the 'excess of the maximum')" % coef[0])
for j in range(J):
    pc = -2 * np.real(1 / RHO[j]); ps = 2 * np.imag(1 / RHO[j])           # -2 Re(e^{i g s}/rho) = -2 Re(1/rho) cos(g s) + 2 Im(1/rho) sin(g s)
    ca, sa = coef[1 + 2 * j], coef[2 + 2 * j]
    print("  j=%d gamma=%7.3f  fit cos %+.3f sin %+.3f   theory cos %+.3f sin %+.3f   amplitude fit %.3f theory %.3f   phase difference %+.2f rad" % (
        j + 1, G[j], ca, sa, pc, ps, math.hypot(ca, sa), math.hypot(pc, ps), math.atan2(sa, ca) - math.atan2(ps, pc)))
fit = X @ coef
try:
    from scipy.optimize import least_squares
    def model(p):
        out = np.full_like(sg, p[0])
        for j in range(3): out += p[1 + 3 * j] * np.sin(p[2 + 3 * j] * sg + p[3 + 3 * j])
        return out
    p0 = [th.mean()]
    for j in range(3): p0 += [-coef[2 + 2 * j], G[j], 0.0]
    r = least_squares(lambda p: model(p) - th, p0)
    print("free-frequency fit of three sinusoids (start at the zeros): omega_1..3 = %s;  true gamma_1..3 = %s;  relative differences %s" % (
        ", ".join("%.3f" % r.x[2 + 3 * j] for j in range(3)), ", ".join("%.3f" % G[j] for j in range(3)), ", ".join("%+.1f%%" % (100 * (r.x[2 + 3 * j] / G[j] - 1)) for j in range(3))))
except ImportError: pass
print("  R^2 of this 6-zero fit: %.3f;   R^2 when the theory coefficients (constant fitted) are used instead of the fitted ones: %.3f" % (
    1 - np.var(th - fit) / np.var(th), 1 - np.var(th - th.mean() - (C_lin(sg, J) - C_lin(sg, J).mean())) / np.var(th)))

# ---------------------------------------------------------------- C, D
FACT = [math.factorial(k) for k in range(12)]; MU = {1: 1, 2: -1, 3: -1, 5: -1, 6: 1}
def li_real(y): return float(_expi(math.log(y))) if _expi else float(mp.li(mp.mpf(y)))
def Ei_asym(z):
    s = np.zeros_like(z)
    for k in range(11): s += FACT[k] / z ** k
    return np.exp(z) / z * s
def smooth(x):
    L = math.log(x); tot = 0.0
    for m, mu in MU.items():
        if x ** (1.0 / m) < 2: continue
        tot += mu / m * li_real(x ** (1.0 / m)); tot -= mu / m * 2.0 * Ei_asym(RHO * L / m).real.sum()
    return tot
def gfun(s, x): return s * smooth(x) - x + s / 2.0
def theta_pred(s):
    A = math.exp(s); gR = s * Rfun(A) - A
    w = min(0.25, 3.0 * math.sqrt(2 * s * math.exp(-s / 2))); sp = 0.2 * 2 * math.pi / G[-1]
    xs = A * (1 + np.arange(-w, w + sp / 2, sp)); f = np.array([s * smooth(x) - x for x in xs]); i = int(f.argmax())
    xs2 = xs[i] + A * np.arange(-sp, sp + sp / 40, sp / 20); gv = [(gfun(s, x), x) for x in xs2]; best, xbest = max(gv)
    return (best - gR) / math.exp(s / 2), xbest
print("\n== C. nonlinear prediction (NZ = %d zeros), calibrated on integer slopes n = 12..%d, tested at non-integer s" % (NZ, int(SMAX)))
nmax = int(SMAX); ints = list(range(10, nmax + 1))
ta = {n: theta_actual(float(n)) for n in ints}; tp = {n: theta_pred(float(n))[0] for n in ints}
d = np.array([tp[n] - ta[n] for n in ints if n >= 12]); bias, sd = d.mean(), d.std()
print("integer n = 12..%d: mean(pred - actual) = %.3f, sd = %.3f (n = 10..%d: correlation %.3f)" % (nmax, bias, sd, nmax, np.corrcoef([ta[n] for n in ints], [tp[n] for n in ints])[0, 1]))
STEP = float(sys.argv[4]) if len(sys.argv) > 4 else 0.25
ss = [x for x in np.arange(10.0 + STEP, SMAX, STEP) if abs(x - round(x)) > 1e-9]
res = []
for s in ss:
    a = theta_actual(s); p = theta_pred(s)[0] - bias; res.append((s, a, p))
res = np.array(res); e = res[:, 2] - res[:, 1]
print("non-integer s (%d values, s = %.2f .. %.2f): correlation(actual, predicted) = %.3f;  prediction error (bias-corrected): mean %.3f  sd %.3f  max |err| %.3f  (units e^(s/2));  spread of theta_actual: sd %.3f" % (
    len(res), res[0, 0], res[-1, 0], np.corrcoef(res[:, 1], res[:, 2])[0, 1], e.mean(), e.std(), np.abs(e).max(), res[:, 1].std()))
print("fraction of the non-integer errors inside +-2.5*sd of the integer calibration (%.3f): %.2f" % (2.5 * sd, np.mean(np.abs(e) <= 2.5 * sd)))
print("   s      theta_actual  theta_pred(bias-corrected)  error")
m12 = res[:, 0] >= 12; print("same for s >= 12 only: error mean %.3f sd %.3f max |err| %.3f; for s < 12: sd %.3f" % (e[m12].mean(), e[m12].std(), np.abs(e[m12]).max(), e[~m12].std()))
for r in res: print("  %5.2f   %8.3f   %8.3f   %8.3f" % (r[0], r[1], r[2], r[2] - r[1]))
print("\n== D. location of the maximum: the predicted function g(x) = n*smooth(x) - x + n/2, evaluated at the TRUE hull vertex prime, versus its maximum (units e^(n/2))")
for n in ints:
    k = float(n) * K - P; iv = int(np.argmax(k)); pv = P[iv]
    th_p, xb = theta_pred(float(n)); A = math.exp(n); gR = n * Rfun(A) - A
    gv = (gfun(float(n), pv) - gR) / math.exp(n / 2)
    print("  n = %2d  true vertex p = %.0f  predicted x* = %.0f   (p - x*)/e^n = %+.2e   g(p) = %.3f  g(x*) = %.3f  deficit %.3f" % (n, pv, xb, (pv - xb) / A, gv, th_p, th_p - gv))
