"""Independent (numpy, quadratic DP vectorised over class tuples) recomputation of the capped far-regime bound.
Usage: python3 independent_far_check_capped.py n P Ycap [batch]
Different code path from src/far_bound_capped.c (no Fenwick tree, no OpenMP, different indexing).
For every tuple r=(r_p)_{p<=P}, r_p in 1..p-1, A = {t in [0,Ycap] : t mod p != r_p for all p<=P}.
Chain: offsets 0=b_0<b_1<... multiples of n, all in A, with |A cap (a,b)| >= (b-a)/n - 1 for consecutive members.
Prints U_far (max chain length over all tuples) and the largest chain position with >=2 members (span bound)."""
import sys, itertools, numpy as np
n, P, Y = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
batch = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
primes = [p for p in range(2, P + 1) if all(p % q for q in range(2, int(p ** .5) + 1))]
J = Y // n
t = np.arange(Y + 1)
total = int(np.prod([p - 1 for p in primes]))
best = 0; reach = 0; done = 0
idx_all = np.arange(total, dtype=np.int64)
for s in range(0, total, batch):
    ids = idx_all[s:s + batch]; T = len(ids)
    A = np.ones((T, Y + 1), dtype=bool); rem = ids.copy()
    for p in primes:
        r = 1 + (rem % (p - 1)); rem //= (p - 1)
        A &= (t[None, :] % p) != r[:, None]
    C = np.cumsum(A, axis=1, dtype=np.int32)            # C[x] = |A cap [0,x]|
    js = np.arange(J + 1)
    G = C[:, js * n] - js[None, :]                      # C[n i] - i
    Fm = np.empty_like(G); Fm[:, 0] = 0; Fm[:, 1:] = C[:, js[1:] * n - 1] - js[None, 1:]   # C[n j - 1] - j
    inA = A[:, js * n]
    dp = np.zeros((T, J + 1), dtype=np.int16); dp[:, 0] = 1
    for j in range(1, J + 1):
        m = (Fm[:, j, None] - G[:, :j] >= -1) & (dp[:, :j] > 0)
        cand = np.where(m, dp[:, :j] + 1, 0).max(axis=1)
        dp[:, j] = np.where(inA[:, j], cand, 0)
    b = int(dp.max()); best = max(best, b)
    two = np.nonzero((dp >= 2).any(axis=0))[0]
    if len(two): reach = max(reach, int(two.max()) * n)
    done += T
print(f"n={n} P={P} Ycap={Y} tuples={total}: U_far={best}, largest reachable chain position={reach}")
