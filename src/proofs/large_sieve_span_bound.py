"""Exact-rational version of the span bound from Theorem 19.13 (Montgomery-Vaughan, MNT II, p.165).
For a line of slope n with first point x1 and last point x1+y: primes in (x1, x1+y] number y/n.
Let Q>=2 with L(Q) = sum_{q<=Q} mu^2(q)/phi(q) > n.  Then y <= T(Q) = (pi(Q) + Q^2/L(Q)) / (1/n - 1/L(Q)).
Prints Y(n) = floor(min_Q T(Q)) over 2 <= Q <= QMAX, using exact fractions (no floating point)."""
from fractions import Fraction
from math import gcd, exp
import sys
QMAX = 20000
def factor_tables(N):
    spf = list(range(N + 1))
    for i in range(2, int(N ** .5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j: spf[j] = i
    return spf
spf = factor_tables(QMAX)
def mu2_phi(q):
    ph = 1; m = q
    while m > 1:
        p = spf[m]; e = 0
        while m % p == 0: m //= p; e += 1
        if e > 1: return False, 0
        ph *= p - 1
    return True, ph
L = [Fraction(0)] * (QMAX + 1); pi = [0] * (QMAX + 1); s = Fraction(0); cnt = 0
for q in range(1, QMAX + 1):
    ok, ph = mu2_phi(q)
    if ok: s += Fraction(1, ph)
    if q > 1 and spf[q] == q: cnt += 1
    L[q] = s; pi[q] = cnt
for n in range(1, 11):
    best = None
    for Q in range(2, QMAX + 1):
        if L[Q] > n:
            T = (pi[Q] + Fraction(Q * Q) / L[Q]) / (Fraction(1, n) - 1 / L[Q])
            if best is None or T < best[0]: best = (T, Q)
    T, Q = best
    print(f"n={n:2d}  Q={Q:5d}  Y(n) = floor(T) = {int(T)}   (e^(2n) = {exp(2*n):.1f})")
