#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""c_sequence_checks - checks behind docs/C_SEQUENCE.md (the intercept sequence c(n)).

   a(n) = maximum number of points (k, prime(k)), prime(k) <= 4*exp(n), on one line of slope n,
   c(n) = smallest intercept c (line prime(k) = n*k - c) that attains a(n).

usage: python3 src/structure/c_sequence_checks.py [NMAX]       (default NMAX = 16; the bound test for n <= 18 takes about 1 minute)

  1. tables:  c(n) <= c_hull(n), delta(n) = c_hull(n) - c(n), gcd(c(n), n) = 1, c(n) increasing           (n <= 24, tabulated values)
  2. window:  centre and half-width of the point set of the best line, from data/results.csv              (numerical observation)
  3. bound:   (a(n), c(n)) recomputed for the bounds B*exp(n), B = 3/2 ... 12, over ALL intercepts c       (n <= NMAX)
  4. whole prime graph, n <= 4: unique maximal lines, lines above the support line, admissibility of the n = 4 pattern
  5. (optional, needs mpmath) c_hull(n) - (n*R(exp(n)) - exp(n)) in units of exp(n/2), n = 3..24         (numerical observation)
  6. scale of delta(n): slope of ln delta(n) against n for the real primes and for the random model         (numerical observation)
Every statement with a reference value is printed with OK / MISMATCH."""
import sys, os, csv
from math import exp, gcd, log
from collections import defaultdict
import numpy as np

DATA = [2, 3, 4, 8, 8, 20, 12, 31, 25, 52, 27, 79, 50, 102, 93, 117, 121, 391, 141, 558, 587, 1069, 503, 2572]
CINT = [-1, 1, 4, 11, 28, 71, 179, 429, 1061, 2603, 6497, 15967, 39825, 98899, 253574, 638591, 1621247, 4132129,
        10566544, 27128411, 69801853, 180191043, 466343633, 1209439339]
CHULL = [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371,
         10578367, 27130829, 69814219, 180215047, 466362424, 1209473911]
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
def ok(f): return "OK" if f else "MISMATCH"

def primes_upto(N):
    """all primes <= N (numpy, odd-only sieve)"""
    nh = (N - 1) // 2
    s = np.ones(nh, dtype=np.bool_)
    for i in range((int(N ** 0.5) - 3) // 2 + 1):
        if s[i]:
            p = 2 * i + 3
            s[(p * p - 3) // 2::p] = False
    return np.concatenate((np.array([2], dtype=np.int64), 2 * np.nonzero(s)[0].astype(np.int64) + 3))

def best_line(n, bound):
    """(a, smallest c attaining a, number of maximisers) over all intercepts c, primes <= bound"""
    P = primes_upto(int(bound))
    c = n * np.arange(1, len(P) + 1, dtype=np.int64) - P
    u, cnt = np.unique(c, return_counts=True)
    a = int(cnt.max()); idx = np.nonzero(cnt == a)[0]
    return a, int(u[idx[0]]), len(idx)

def lines_upto(n, N):
    P = primes_upto(N); d = defaultdict(list)
    for k, p in enumerate(P, 1): d[n * k - int(p)].append(int(p))
    return d

def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    # ---------------------------------------------------------------- 1. tables
    print("== 1. tabulated values (n = 1..24)")
    delta = [h - c for h, c in zip(CHULL, CINT)]
    print("c(n) <= c_hull(n) for all n (Theorem 1):", ok(all(c <= h for c, h in zip(CINT, CHULL))))
    print("delta(n) = c_hull(n) - c(n) =", delta)
    print("delta(n) = 0 only for n = 1, 2:", ok([n + 1 for n, d in enumerate(delta) if d == 0] == [1, 2]))
    print("gcd(c(n), n) = 1 for all n <= 24 (Theorem 2):", ok(all(gcd(abs(c), n + 1) == 1 for n, c in enumerate(CINT))))
    print("c(n) strictly increasing, n <= 24 (observation):", ok(all(CINT[i] < CINT[i + 1] for i in range(23))))
    r = [delta[n - 1] / exp(n / 2) for n in range(8, 25)]
    print("delta(n)/exp(n/2), n = 8..24: min %.3f  max %.3f   mean n=8..14: %.3f   mean n=15..24: %.3f" % (
        min(r), max(r), sum(delta[n - 1] / exp(n / 2) for n in range(8, 15)) / 7,
        sum(delta[n - 1] / exp(n / 2) for n in range(15, 25)) / 10))
    # ---------------------------------------------------------------- 2. window
    print("\n== 2. window of the best line (data/results.csv)")
    path = os.path.join(ROOT, "data", "results.csv")
    if os.path.exists(path):
        rows = list(csv.DictReader(open(path)))[:24]
        cen, rat = [], []
        for rw in rows:
            n = int(rw["n"]); fp = int(rw["first_prime"]); lp = int(rw["last_prime"]); d = delta[n - 1]
            if n >= 12: cen.append((fp + lp) / 2 / exp(n))
            if n >= 8 and d > 0: rat.append((lp - fp) / 2 / exp(n) / (2 * n * d / exp(n)) ** 0.5)
        rat.sort()
        print("(first+last)/2 / exp(n) for n = 12..24: min %.3f max %.3f   (the best line is centred at exp(n))" % (min(cen), max(cen)))
        print("half-width / sqrt(2 n delta / exp(n)) = %.2f median, %.2f .. %.2f (n = 8..24)" % (rat[len(rat) // 2], rat[0], rat[-1]))
    else:
        print("data/results.csv not found - skipped")
    # ---------------------------------------------------------------- 3. bound
    print("\n== 3. bound invariance: (a(n), c(n)) for primes <= B*exp(n), all intercepts, n = 3..%d" % nmax)
    for n in range(3, nmax + 1):
        res = []
        for B in (1.5, 2, 3, 4, 6, 8, 12):
            res.append(best_line(n, B * exp(n))[:2])
        same = all(x == (DATA[n - 1], CINT[n - 1]) for x in res)
        print("n=%2d  (a, c) = %s for B = 3/2, 2, 3, 4, 6, 8, 12 : %s" % (n, res[3], ok(same)), flush=True)
    # ---------------------------------------------------------------- 4. whole graph
    print("\n== 4. whole prime graph, small n  (uses T1, T3, T4 of docs/PROOFS.md)")
    d3 = lines_upto(3, 462)
    top = sorted(d3.items(), key=lambda t: -len(t[1]))[:2]
    print("n=3: every line with 4 points has its first point <= 11 (T3), hence all points <= 11 + Y(3) = 462 (T1).")
    print("     lines among primes <= 462 with most points:", [(c, len(p)) for c, p in top],
          ok(top[0][0] == 4 and len(top[0][1]) == 4 and len(top[1][1]) < 4), "(unique 4-point line c = 4, no 5-point line)")
    d4 = lines_upto(4, 5000)
    print("n=4: c_hull(4) = 13; lines above c = 11 have all points < exp(5.5) = 244.7 (Rosser-Schoenfeld):",
          "c=13 has %d points, c=12 has %d, c=11 has %d" % (len(d4.get(13, [])), len(d4.get(12, [])), len(d4[11])),
          ok(len(d4.get(13, [])) == 5 and len(d4.get(12, [])) == 0 and len(d4[11]) == 8))
    P = primes_upto(80); S = [int(p) - 13 for p in P if 13 <= p <= 73]
    bad = [int(p) for p in primes_upto(100) if len({s % p for s in S}) == p]
    print("n=4: window pattern of the 8-point line (16 primes 13..73): offsets", S)
    print("     primes p <= 100 whose residue classes it covers completely:", bad, ok(bad == []),
          "(empty = admissible, so the quantitative prime k-tuples conjecture would make it recur, as in PROOFS.md T5)")
    P = primes_upto(30); S3 = [int(p) - 5 for p in P if 5 <= p <= 23]
    bad3 = [int(p) for p in primes_upto(30) if len({s % p for s in S3}) == p]
    print("n=3: window pattern of the 4-point line covers all classes mod", bad3, ok(bad3 == [5]), "(not admissible: cannot recur)")
    # ---------------------------------------------------------------- 5. hull offset
    try:
        import mpmath as mp
    except ImportError:
        mp = None
        print("\n== 5. skipped (mpmath not installed)")
    if mp is not None:
        mp.mp.dps = 40
        print("\n== 5. c_hull(n) - (n*R(exp(n)) - exp(n)), in units of exp(n/2)   (R = Riemann R function; numerical observation)")
        v = []
        for n in range(3, 25):
            e = mp.e ** n
            v.append(float((CHULL[n - 1] - (n * mp.riemannr(e) - e)) / mp.e ** (mp.mpf(n) / 2)))
        print("n = 3..24:", [round(x, 3) for x in v])
        print("all positive:", ok(min(v) > 0), "  min %.3f  max %.3f  mean %.3f" % (min(v), max(v), sum(v) / len(v)))
    # ---------------------------------------------------------------- 6. scale of delta
    print("\n== 6. scale of delta(n):  ln delta(n) = alpha*n + const;  delta ~ K*n*e^(n/3) predicts alpha = 1/3 + 1/n_mean (about 0.39), delta ~ e^(n/2) predicts 0.5 + 1/n")
    def slope(ns, vals):
        x = np.array(ns, float); y = np.log(np.array(vals, float)); xm = x.mean()
        sl = ((x - xm) * (y - y.mean())).sum() / ((x - xm) ** 2).sum()
        res = y - y.mean() - sl * (x - xm); se = res.std(ddof=2) / np.sqrt(((x - xm) ** 2).sum())
        return sl, se
    ns = list(range(8, 25)); sl, se = slope(ns, [delta[n - 1] for n in ns])
    print("real primes, n = 8..24: alpha = %.3f +- %.3f" % (sl, se))
    g = np.exp(np.mean([np.log(delta[n - 1] / (n * exp(n / 3))) for n in ns]))
    r = [delta[n - 1] / (n * exp(n / 3)) for n in ns]
    print("real primes: delta/(n*e^(n/3)): geometric mean %.2f, min %.2f, max %.2f" % (g, min(r), max(r)))
    fn = os.path.join(ROOT, "data", "random_model", "depth_independent.txt")
    if os.path.exists(fn):
        import statistics as stt
        dm = defaultdict(list)
        for line in open(fn):
            f = line.split()
            if len(f) >= 6: dm[int(f[0])].append(int(f[5]))
        mns = sorted(dm); med = [stt.median(dm[n]) for n in mns]
        sl2, se2 = slope(mns, med)
        print("independent random model, medians, n = %d..%d: alpha = %.3f +- %.3f;  median depth/(n*e^(n/3)) = %s" % (
            mns[0], mns[-1], sl2, se2, [round(m / (n * exp(n / 3)), 2) for n, m in zip(mns, med)]))
    else:
        print("data/random_model/depth_independent.txt not found - model slope skipped")

if __name__ == "__main__":
    main()
