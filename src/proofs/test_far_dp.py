"""Validate the chain DP used in the far-regime bound against brute force on toy cases.
Toy problem: given slope n, small primes list `pr`, class choice r_p (!= 0), window length Y: A = offsets in [0,Y] avoiding the classes.
  DP  : longest chain 0=q_0<q_1<..., q_i in A, multiples of n, |A cap (q_a,q_b)| >= (q_b-q_a)/n - 1 for consecutive q's.
  BRUTE: max over all subsets S of A containing 0 of #{j : s_j = n*j} (s sorted) -- the number of line points of an actual configuration.
They must agree for every random case (DP is the relaxation's exact optimum)."""
import random, itertools

def dp_best(A, n, Y):
    C=[0]*(Y+1); c=0
    for t in range(Y+1):
        c += A[t]; C[t]=c
    dp={0:1}
    for b in range(n, Y+1, n):
        if not A[b]: continue
        best=0
        for a,v in dp.items():
            if C[b-1]-C[a] >= (b-a)//n - 1: best=max(best,v+1)
        if best: dp[b]=best
    return max(dp.values())

def brute_best(A, n, Y):
    pos=[t for t in range(1,Y+1) if A[t]]; best=1
    for r in range(len(pos)+1):
        for sub in itertools.combinations(pos, r):
            S=(0,)+sub
            best=max(best, sum(1 for j,s in enumerate(S) if s==n*j))
    return best

random.seed(7); bad=0; cases=0
for _ in range(400):
    n=random.choice([2,3,4,5,6]); Y=random.choice([30,40,48,60])
    pr=[2,3,5,7][:random.randint(2,4)]
    cls={p:random.randint(1,p-1) for p in pr}
    A=[all(t%p!=cls[p] for p in pr) for t in range(Y+1)]
    if sum(A) > 21: continue                      # keep brute force small
    cases+=1
    if dp_best(A,n,Y)!=brute_best(A,n,Y): bad+=1; print("MISMATCH",n,Y,cls)
print("cases",cases,"mismatches",bad)
