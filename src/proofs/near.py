"""Near case of the proof: lines whose FIRST point is a prime <= P.
All points then lie within first_point + Y(n), where Y(n) is a proven span bound for lines of slope n
(PROOFS.md T1; exact values from src/large_sieve_span_bound.py, derived from the large sieve, Theorem 19.13 of
Montgomery-Vaughan MNT II).   Usage: python3 near.py n P [Ycap]   (default Ycap = Y(n) from the table below)"""
import sys
import numpy as np
from math import exp
n, Pm = int(sys.argv[1]), int(sys.argv[2])
Y_LS = {1: 6, 2: 56, 3: 451, 4: 4662, 5: 41651, 6: 374396, 7: 3118759, 8: 26840126}   # floor(T), exact rational computation
Ycap = int(sys.argv[3]) if len(sys.argv) > 3 else Y_LS.get(n, int(4 * exp(2 * n)))
N = Pm + Ycap + 10
s = np.ones(N + 1, bool); s[:2] = False
for i in range(2, int(N ** .5) + 1):
    if s[i]: s[i*i::i] = False
P = np.nonzero(s)[0].astype(np.int64); k = np.arange(1, len(P) + 1)
best = 0
for k1 in range(1, int((P <= Pm).sum()) + 1):
    x1 = int(P[k1 - 1]); c = n * k1 - x1
    best = max(best, int(((n * k - P) == c).sum()))
print(f"n={n}: max points on a line whose first point is <= {Pm}: {best}")
