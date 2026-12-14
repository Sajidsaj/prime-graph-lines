#!/usr/bin/env python3
"""Numerical checks of the structural statements in FINDINGS.md.
 (1) gcd(c(n), n)=1 for the best intercepts  (proved in FINDINGS.md, Prop. 1)
 (2) c_hull(n) = max_k (n*k - prime(k)) versus  n*li(e^n) - e^n   (Ei(n) = li(e^n))
 (3) delta(n) = c_hull(n) - c(n)   (depth of best line below the hull support line)
 (4) K(n) = a(n)*phi(n)/exp(n/3)
Data (embedded below): a(n) and best intercepts c(n) for n = 1..24 (data/results.csv), c_hull(n) for n = 1..24 (data/convex_hull_check.txt);
intercepts of the lower-bound lines for n = 25, 26 (src/search/wide_scan.c). Needs mpmath, sympy, numpy.
Run: python3 src/structure/structure_checks.py
"""
import sys
from math import gcd, exp
from mpmath import mp, ei, mpf, sqrt, e as E
from sympy import totient
mp.dps = 30
a = [2,3,4,8,8,20,12,31,25,52,27,79,50,102,93,117,121,391,141,558,587,1069,503,2572]
c = [-1,1,4,11,28,71,179,429,1061,2603,6497,15967,39825,98899,253574,638591,1621247,4132129,10566544,27128411,69801853,180191043,466343633,1209439339]
# c_hull(n) = max_k (n*k - prime(k)), n = 1..24: computed from the hull of all primes <= 1.3e11 (src/crosschecks/convex_hull.c, data/convex_hull_check.txt)
chull = dict(zip(range(1, 25), [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371,
                                10578367, 27130829, 69814219, 180215047, 466362424, 1209473911]))
print("n  gcd(c,n)  a(n)  K=a*phi/e^(n/3)  c_hull  Ehull=n*Ei(n)-e^n  (c_hull-Ehull)/e^(n/2)  delta=c_hull-c  delta/e^(n/2)  delta/(n e^(n/3))")
for n in range(1, 25):
    cn, an = c[n-1], a[n-1]
    g = gcd(abs(cn), n)
    ph = int(totient(n))
    K = an*ph/exp(n/3)
    row = f"{n:2d} {g:3d} {an:5d} {K:7.3f}"
    if n in chull:
        Eh = n*ei(n) - mp.e**n
        d1 = (chull[n]-Eh)/mp.e**(mpf(n)/2)
        dl = chull[n]-cn
        row += f" {chull[n]:12d} {float(Eh):16.1f} {float(d1):8.3f} {dl:9d} {dl/exp(n/2):7.3f} {dl/(n*exp(n/3)):7.3f}"
    print(row)

# ---- hold-out test of the size law a(n) ~ K e^(n/3)/phi(n): fit K on n=8..20, predict n=21..26 ----
import math
lower = {25:1010, 26:3368}
Ks = [a[n-1]*int(totient(n))/exp(n/3) for n in range(8, 21)]
Kfit = math.exp(sum(math.log(k) for k in Ks)/len(Ks))
sd = (sum((math.log(k)-math.log(Kfit))**2 for k in Ks)/(len(Ks)-1))**0.5
print(f"\nhold-out: K fitted on n=8..20 (geometric mean) = {Kfit:.3f}, sd of log K = {sd:.3f}")
print("n  phi  predicted  actual   actual/predicted")
for n in range(21, 27):
    pred = Kfit*exp(n/3)/int(totient(n))
    act = a[n-1] if n <= 24 else lower[n]
    print(f"{n} {int(totient(n)):3d} {pred:9.0f} {act:7d}{'+' if n>24 else ' '}  {act/pred:6.2f}")

# ---- intercept law with Riemann's R and with li; hull offset ----
from mpmath import riemannr
c_extra = {25:3143446011, 26:8186308831}   # intercepts of the lower-bound lines found by wide_scan.c
print("\nn   (c-(nR-e^n))/e^(n/2)   (c-(n li-e^n))/e^(n/2)   (c_hull-(nR-e^n))/e^(n/2)")
vals_R = []; vals_li = []; vals_h = []
for n in range(3, 27):
    cn = c[n-1] if n <= 24 else c_extra[n]
    x = mp.e**n; s = mp.e**(mpf(n)/2)
    r1 = (cn - (n*riemannr(x) - x))/s; r2 = (cn - (n*ei(n) - x))/s
    r3 = ((chull[n] - (n*riemannr(x) - x))/s) if (n in chull and n <= 24) else None
    vals_R.append(float(r1)); vals_li.append(float(r2))
    if r3 is not None: vals_h.append(float(r3))
    print(f"{n:2d} {float(r1):8.3f} {float(r2):8.3f} {('%8.3f' % float(r3)) if r3 is not None else '   -'}")
import statistics as stt
print(f"R-offset: min {min(vals_R):.2f} max {max(vals_R):.2f} mean {stt.mean(vals_R):.2f} sd {stt.pstdev(vals_R):.2f}")
print(f"li-offset: min {min(vals_li):.2f} max {max(vals_li):.2f} mean {stt.mean(vals_li):.2f}")
print(f"hull R-offset n=3..24: min {min(vals_h):.2f} max {max(vals_h):.2f} mean {stt.mean(vals_h):.2f}; n>=10: mean {stt.mean(vals_h[7:]):.2f} min {min(vals_h[7:]):.2f} max {max(vals_h[7:]):.2f}")

# ---- log-linear fit of a(n) on n and log phi(n) ----
import numpy as np
for lo in (5, 8, 10):
    ns = np.arange(lo, 25); y = np.log([a[n-1] for n in ns]); ph = np.log([int(totient(int(n))) for n in ns])
    X = np.column_stack([np.ones(len(ns)), ns.astype(float), ph])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]; res = y - X@beta; s2 = res@res/(len(y)-3); cov = s2*np.linalg.inv(X.T@X)
    X2 = X[:, :2]; b2 = np.linalg.lstsq(X2, y, rcond=None)[0]; r2 = y - X2@b2
    print(f"fit n>={lo}: log a = {beta[0]:.3f} + {beta[1]:.4f}*n + {beta[2]:.3f}*log phi(n); se ({np.sqrt(cov[1,1]):.4f}, {np.sqrt(cov[2,2]):.3f}); resid sd {np.sqrt(s2):.3f};"
          f" without phi: slope {b2[1]:.4f}, resid sd {np.sqrt(r2@r2/(len(y)-2)):.3f}")

# ---- delta statistics ----
d = [(n, chull[n]-c[n-1]) for n in range(15, 25)]
print("delta/e^(n/2), n=15..24:", [round(v/exp(n/2), 2) for n, v in d])
print("delta/(n e^(n/3)), n=15..24:", [round(v/(n*exp(n/3)), 2) for n, v in d])

print("\nmodel prediction only (NOT computed values), K = %.2f:" % Kfit)
for n in range(27, 31):
    print(f"a({n}) ~ {Kfit*exp(n/3)/int(totient(n)):.0f}   (phi = {int(totient(n))})")
