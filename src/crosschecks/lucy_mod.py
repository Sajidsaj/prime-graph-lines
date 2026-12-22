import numpy as np, sys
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
