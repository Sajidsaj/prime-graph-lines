"""Independent (pure Python) recomputation of U_far(n, P) for n = 3, 4 (P = 11), without the C code.
Window bound per class tuple: y/n + 1 <= |A cap [0,y]| <= d*y + dev, dev = max_x (C[x] - d*x) over one period (rigorous).
Prints U_far(n) (expected 3 and 8) and the largest window bound used."""
import itertools, sys
from fractions import Fraction

def run(n, primes):
    M=1
    for p in primes: M*=p
    phi=1
    for p in primes: phi*=p-1
    d=Fraction(phi, M); assert d < Fraction(1, n)
    best=0; worst=0
    ranges=[range(1,p) for p in primes]
    for r in itertools.product(*ranges):
        A=[all(x%p!=rr for p,rr in zip(primes,r)) for x in range(M)]
        C=[0]*M; c=0; dev=Fraction(-10**9)
        for x in range(M):
            c+=A[x]; C[x]=c; v=c-d*x
            if v>dev: dev=v
        y0=int((dev-1)/(Fraction(1,n)-d))+2*n+10; worst=max(worst,y0)
        def cnt(x): return C[x%M]+(x//M)*phi
        dp={0:1}
        for b in range(n, y0+1, n):
            if not A[b%M]: continue
            bv=0
            for a,v in dp.items():
                if cnt(b-1)-cnt(a) >= (b-a)//n - 1 and v+1>bv: bv=v+1
            if bv: dp[b]=bv
        best=max(best,max(dp.values()))
    return best, worst

for n in (3,4):
    print("n",n,"P=11 -> U_far =",*run(n,[2,3,5,7,11])[:1])
