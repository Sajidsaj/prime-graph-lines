#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""profile_correlation - how smooth is the count profile m_n(c) = #{k : n*k - prime(k) = c, prime(k) <= 4*exp(n)} near the best line?

usage: python3 src/structure/profile_correlation.py [NMIN NMAX]     (default 10 19; about 30 s)
For every n, the levels c with gcd(c, n) = 1 (the only ones that can be visited) in the strip 0 .. 4*e^(n/2) below the support line are taken in increasing order;
the slowly varying trend (running mean over 40*phi(n) levels) is removed and the correlation between the residuals of levels that are `lag` admissible levels apart is printed.
Numerical observation (docs/C_SEQUENCE.md, 3.5): the correlation stays high (about 0.6 to 0.8 even 16 levels apart), so the near-optimal lines form a cluster and the
maximum is a noisy peak on a smooth ridge of width of several n."""
import sys
from math import exp, gcd
import numpy as np
HULL = [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371, 10578367]
def primes_upto(N):
    nh = (N - 1) // 2; s = np.ones(nh, dtype=np.bool_)
    for i in range((int(N ** 0.5) - 3) // 2 + 1):
        if s[i]:
            p = 2 * i + 3; s[(p * p - 3) // 2::p] = False
    return np.concatenate((np.array([2], dtype=np.int64), 2 * np.nonzero(s)[0].astype(np.int64) + 3))
def main():
    a, b = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (10, 19)
    print("detrended correlation of m(c) at admissible levels `lag` apart (lag 1, 2, 4, 8, 16)")
    for n in range(a, b + 1):
        P = primes_upto(int(4 * exp(n))); c = n * np.arange(1, len(P) + 1, dtype=np.int64) - P
        W = int(4 * exp(n / 2)); lo = HULL[n - 1] - W
        cnt = np.bincount(c[c >= lo] - lo, minlength=W + 20).astype(float)
        idx = np.array([i for i in range(len(cnt)) if gcd(i + lo, n) == 1]); v = cnt[idx]
        phi = sum(1 for r in range(1, n + 1) if gcd(r, n) == 1)
        w = 40 * phi + 1; pad = np.pad(v, (w // 2, w // 2), mode="edge")
        trend = np.convolve(pad, np.ones(w) / w, mode="valid")[:len(v)]
        res = v - trend
        cor = [np.corrcoef(res[:-L], res[L:])[0, 1] for L in (1, 2, 4, 8, 16)]
        print("n=%2d  " % n + "  ".join("lag %2d: %.2f" % (L, r) for L, r in zip((1, 2, 4, 8, 16), cor)))
if __name__ == "__main__":
    main()
