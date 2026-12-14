"""Extended cross-check with A376187 for m = 46..79 using integer slopes n = 1..60 and primes <= 2*10^6.
Known values (Alekseyev, Sep 27 2024) and upper bounds a(46) <= 1231981, a(49) <= 1273403 (Corneth, Apr 21 2026) are compared
with the smallest largest-prime of an integer-slope line with exactly m prime points."""
import numpy as np
N=2_000_000
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0].astype(np.int64); k=np.arange(1,len(P)+1); res={}
for n in range(1,61):
    d=n*k-P; o=np.argsort(d,kind='stable'); ds=d[o]; ps=P[o]
    b=np.flatnonzero(np.diff(ds))+1; st=np.r_[0,b]; en=np.r_[b,len(ds)]; cnt=en-st
    for m in range(46,80):
        sel=cnt==m
        if sel.any():
            T=int(ps[en[sel]-1].min())
            if m not in res or T<res[m][0]: res[m]=(T,n)
for m in range(46,80): print(m,res.get(m))
