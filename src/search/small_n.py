"""Exhaustive search for small n (n <= 19; needs about 1 GB at n = 19) with numpy.
a(n) = max over c of #{k : prime(k) = n*k - c}, over all primes <= 4*exp(n) (floor).
Usage: python3 small_n.py 1 19
"""
import sys
import numpy as np
from math import exp

def sieve(N):
    s = np.ones(N + 1, bool); s[:2] = False
    for i in range(2, int(N ** .5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

lo, hi = int(sys.argv[1]), int(sys.argv[2])
P = sieve(int(4 * exp(hi)))
for n in range(lo, hi + 1):
    p = P[P <= int(4 * exp(n))]
    k = np.arange(1, len(p) + 1)
    u, c = np.unique(n * k - p, return_counts=True)
    m = c.max()
    print(n, m, [int(x) for x in u[c == m]])
