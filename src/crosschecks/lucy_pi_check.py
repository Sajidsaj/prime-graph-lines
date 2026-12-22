#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""lucy_pi_check - independent check of c_hull(n) = n*pi(p) - p: computes pi(p) and pi(p-1) with Lucy_Hedgehog's algorithm (numpy, O(p^(3/4)), seconds for p ~ 2e11),
a method that shares nothing with the sieve of src/search/profile_dump.c or the hull program.
usage:  python3 src/crosschecks/lucy_pi_check.py [n p]          default: the three cases of docs/PROFILE.md,
   n = 25, p = 71475605611  ->  3143634039;  n = 26, p = 195791070353  ->  8186375345;  n = 27, p = 531775155419  ->  21356572033"""
import sys
import numpy as np
from math import isqrt

def prime_pi(n):
    r = isqrt(n)
    small = np.arange(-1, r, dtype=np.int64)          # small[v] = v - 1 initially, v = 0..r
    large = n // np.arange(1, r + 1, dtype=np.int64) - 1
    for p in range(2, r + 1):
        if small[p] == small[p - 1]: continue
        pc = small[p - 1]; p2 = p * p
        lim = min(r, n // p2)
        i = np.arange(1, lim + 1, dtype=np.int64); ip = i * p; m = ip <= r
        val = np.empty(lim, dtype=np.int64)
        val[m] = large[ip[m] - 1]; val[~m] = small[n // ip[~m]]
        large[:lim] -= val - pc
        if p2 <= r:
            v = np.arange(p2, r + 1, dtype=np.int64); small[p2:] -= small[v // p] - pc
    return int(large[0])

if __name__ == "__main__":
    print("sanity: pi(10^10) =", prime_pi(10**10), "(known 455052511)")
    cases = [(int(sys.argv[1]), int(sys.argv[2]))] if len(sys.argv) > 2 else [(25, 71475605611), (26, 195791070353), (27, 531775155419)]
    for n, p in cases:
        a = prime_pi(p); b = prime_pi(p - 1)
        print("n = %d, p = %d:  pi(p) = %d  pi(p-1) = %d  => p is prime: %s;   n*pi(p) - p = %d" % (n, p, a, b, a == b + 1, n * a - p))
