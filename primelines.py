#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""primelines - reproduce and check the OEIS sequence

    a(n) = maximum number of points (k, prime(k)) with prime(k) <= 4*exp(n)
           that lie on one straight line of slope n,

equivalently the maximum over integers c of #{k : prime(k) = n*k - c, prime(k) <= 4*exp(n)}.

Commands (every result with a reference value is printed with OK / MISMATCH):

  compute N          exhaustive search for slope N: a(N) and all intercepts c attaining it
                     (numpy; practical for N <= 19, about 1 minute; for 17 <= N <= 24 use src/search/exhaustive.c, for 25 <= N <= 27 src/search/exh_levels.cpp)
  table A B          a(n) and the intercepts attaining it, n = A..B
  verify N C         recount the points of the line prime(k) = N*k - C (bound 4*exp(N)) and print the first and last point
  minprime N M       smallest largest-prime over slope-N lines with exactly M prime points (cf. OEIS A376187)
  hull N             support-line intercept c_hull(N) = max_k (N*k - prime(k)) of the whole prime graph, with no search bound
                     (the maximum is attained for primes <= exp(N + 3/2) by Rosser-Schoenfeld 1962, Theorem 2 (3.4);
                     segmented sieve, N <= 19 takes under a minute)
  predict N          numerical predictions (NOT proofs): intercept N*R(exp(N)) - exp(N) and size K*exp(N/3)/phi(N)
                     (needs mpmath for R)
  selftest           recompute a(1..12), the 79-point line, the A376187 cross-check, c_hull(1..12), and the gcd(c, n) = 1 property

Needs numpy (and mpmath for `predict`).  See README.md and docs/ for the proofs and the evidence."""
import sys
from math import exp, gcd, floor
import numpy as np

# ---- reference values (published in the OEIS entry; recomputed by `selftest`) ---------------------------------------------
DATA = [2, 3, 4, 8, 8, 20, 12, 31, 25, 52, 27, 79, 50, 102, 93, 117, 121, 391, 141, 558, 587, 1069, 503, 2572, 1010, 3368, 2739]
CINT = [-1, 1, 4, 11, 28, 71, 179, 429, 1061, 2603, 6497, 15967, 39825, 98899, 253574, 638591, 1621247, 4132129,
        10566544, 27128411, 69801853, 180191043, 466343633, 1209439339, 3143446011, 8186308831, 21356506643]
CHULL = [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371,
         10578367, 27130829, 69814219, 180215047, 466362424, 1209473911, 3143634039, 8186375345, 21356572033]
A376187 = [2, 3, 7, 23, 47, 181, 83, 73, 1069, 521, 701, 1627, 691, 4271, 4261, 3733, 3943, 3929, 10369, 509, 10463,
           24683, 10259, 4297, 4159, 34963, 4021, 157907, 24923, 24691, 4027, 162007, 26759, 27283, 164821, 164503,
           187721, 164839, 27067, 180437, 27143, 27059, 164663, 27043, 189961]
K_FIT = 6.19   # geometric mean of a(n)*phi(n)/exp(n/3) for n = 8..20 (docs/FINDINGS.md, Section 5)


def sieve(limit):
    """All primes <= limit (numpy, odd-only would be faster; kept simple)."""
    s = np.ones(limit + 1, bool)
    s[:2] = False
    for i in range(2, int(limit ** .5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def bound(n):
    """The search bound of the definition: prime(k) <= 4*exp(n)."""
    return int(4 * exp(n))


def phi(n):
    return sum(1 for r in range(1, n + 1) if gcd(r, n) == 1)


def groups(n, P):
    p = P[P <= bound(n)]
    k = np.arange(1, len(p) + 1)
    d = n * k - p
    o = np.argsort(d, kind='stable')
    ds, ps = d[o], p[o]
    b = np.flatnonzero(np.diff(ds)) + 1
    st = np.r_[0, b]
    en = np.r_[b, len(ds)]
    return ds, ps, st, en


def compute(n, P=None):
    P = sieve(bound(n)) if P is None else P
    ds, ps, st, en = groups(n, P)
    cnt = en - st
    m = int(cnt.max())
    return m, [int(x) for x in ds[st[cnt == m]]]


def verify(n, c):
    P = sieve(bound(n))
    k = np.arange(1, len(P) + 1)
    mask = (n * k - P) == c
    kk, pp = k[mask], P[mask]
    return len(kk), ((int(kk[0]), int(pp[0]), int(kk[-1]), int(pp[-1])) if len(kk) else None)


def minprime(n, m, P=None):
    P = sieve(bound(n)) if P is None else P
    ds, ps, st, en = groups(n, P)
    sel = (en - st) == m
    if not sel.any():
        return None
    i = np.argmin(ps[en[sel] - 1])
    return int(ps[en[sel] - 1][i]), int(ds[st[sel]][i])


def hull(n, seg=1 << 24):
    """c_hull(n) = max_k (n*k - prime(k)).  Returns (c, k_first, p_first, [all (k, p) attaining c among primes <= exp(n+3/2)]).
    For n >= 2 the maximum is attained for p <= exp(n + 3/2) (Rosser-Schoenfeld 1962, Theorem 2, (3.4): pi(x) < x/(log x - 3/2)
    for x > exp(3/2), so n*pi(x) - x < 0 for x > exp(n + 3/2), while c_hull(n) >= 2n - 3 > 0)."""
    limit = 1000 if n == 1 else int(exp(n + 1.5)) + 1
    base = sieve(int(limit ** .5) + 1)
    best, arg, k0 = None, [], 0
    lo = 2
    while lo <= limit:
        hi = min(lo + seg - 1, limit)
        s = np.ones(hi - lo + 1, bool)
        for q in base:
            if q * q > hi:
                break
            start = max(q * q, ((lo + q - 1) // q) * q)
            s[start - lo::q] = False
        p = np.nonzero(s)[0].astype(np.int64) + lo
        if len(p):
            v = n * (k0 + np.arange(1, len(p) + 1, dtype=np.int64)) - p
            m = int(v.max())
            if best is None or m > best:
                best, arg = m, []
            if m == best:
                idx = np.flatnonzero(v == m)
                arg += [(int(k0 + i + 1), int(p[i])) for i in idx]
            k0 += len(p)
        lo = hi + 1
    return best, arg[0][0], arg[0][1], arg


def predict(n):
    try:
        import mpmath as mp
    except ImportError:
        return None
    mp.mp.dps = 40
    x = mp.e ** n
    return float(n * mp.riemannr(x) - x), K_FIT * exp(n / 3) / phi(n)


def selftest():
    ok = True
    P = sieve(bound(16))
    for n in range(1, 13):
        m, cs = compute(n, P)
        good = (m == DATA[n - 1] and CINT[n - 1] in cs)
        ok &= good
        print(f"n={n:2d} a(n)={m:3d} c={cs}  {'OK' if good else 'MISMATCH'}")
    cnt, info = verify(12, 15967)
    good = (cnt == 79 and info == (12125, 129533, 17484, 193841))
    ok &= good
    print("79-point line y=12x-15967:", cnt, info, "OK" if good else "MISMATCH")
    for n in (1, 2, 3, 4, 6, 7, 8):
        r = minprime(n, DATA[n - 1], P)
        ref = A376187[DATA[n - 1] - 1]
        good = (r is not None and r[0] == ref)
        ok &= good
        print(f"A376187({DATA[n-1]}) = {ref}; slope {n} gives {r[0] if r else None}  {'OK' if good else 'MISMATCH'}")
    good = all(a == 1 or gcd(c, n) == 1 for n, (a, c) in enumerate(zip(DATA, CINT), 1))
    ok &= good
    print("gcd(c(n), n) = 1 for n = 1..27 (Proposition 1):", "OK" if good else "MISMATCH")
    for n in range(1, 13):
        c, k, p, arg = hull(n)
        good = (c == CHULL[n - 1])
        ok &= good
        print(f"c_hull({n}) = {c} (k={k}, p={p})  {'OK' if good else 'MISMATCH'}")
    print("ALL OK" if ok else "SOME MISMATCH")
    return ok


def main(a):
    if len(a) == 2 and a[0] == "compute":
        n = int(a[1])
        m, cs = compute(n)
        print(f"a({n}) = {m}  attained by c = {cs}")
    elif len(a) == 3 and a[0] == "table":
        lo, hi = int(a[1]), int(a[2])
        P = sieve(bound(hi))
        for n in range(lo, hi + 1):
            m, cs = compute(n, P)
            print(n, m, cs)
    elif len(a) == 3 and a[0] == "verify":
        n, c = int(a[1]), int(a[2])
        m, info = verify(n, c)
        print(f"line prime(k) = {n}*k - {c}: {m} points" +
              (f"; first (k={info[0]}, p={info[1]}), last (k={info[2]}, p={info[3]})" if info else ""))
    elif len(a) == 3 and a[0] == "minprime":
        r = minprime(int(a[1]), int(a[2]))
        print("no slope-%s line with exactly %s points within the bound" % (a[1], a[2]) if r is None
              else f"smallest largest prime = {r[0]} (c = {r[1]})")
    elif len(a) == 2 and a[0] == "hull":
        n = int(a[1])
        c, k, p, arg = hull(n)
        print(f"c_hull({n}) = {c}, attained first at k = {k} (prime {p}); all maximizers: {arg}")
        if n <= len(CHULL):
            print("matches the table in docs/FINDINGS.md:", "OK" if c == CHULL[n - 1] else "MISMATCH")
    elif len(a) == 2 and a[0] == "predict":
        n = int(a[1])
        r = predict(n)
        if r is None:
            print("mpmath is needed for `predict` (pip install mpmath)")
        else:
            print(f"numerical predictions for n = {n} (not proofs):")
            print(f"  intercept of the best line ~ n*R(e^n) - e^n = {r[0]:.0f}  (observed error about 0.5*e^(n/2) = {0.5*exp(n/2):.0f})")
            print(f"  size a(n) ~ {K_FIT}*exp(n/3)/phi(n) = {r[1]:.0f}  (scatter about 25%)")
    elif a == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    else:
        print(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
