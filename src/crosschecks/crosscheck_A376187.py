"""Cross-check against OEIS A376187 (minimum largest prime on a line with exactly m prime points, any slope).
For integer slopes n = 1..16 compute the smallest largest-prime of a slope-n line with exactly m points and compare with
the 45 listed A376187 terms (m = 1..45, data copied from the OEIS page). Expected: never smaller, and equal for m = 2..45."""
import numpy as np
from math import exp
L=[2,3,7,23,47,181,83,73,1069,521,701,1627,691,4271,4261,3733,3943,3929,10369,509,10463,24683,10259,4297,4159,34963,4021,157907,24923,24691,4027,162007,26759,27283,164821,164503,187721,164839,27067,180437,27143,27059,164663,27043,189961]
M=len(L); N=int(4*exp(16))+100
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0].astype(np.int64); best={}
for n in range(1,17):
    p=P[P<=int(4*exp(n))+100]; k=np.arange(1,len(p)+1); d=n*k-p
    o=np.argsort(d,kind='stable'); ds=d[o]; ps=p[o]
    b=np.flatnonzero(np.diff(ds))+1; st=np.r_[0,b]; en=np.r_[b,len(ds)]; cnt=en-st
    for m in range(2,M+1):
        sel=cnt==m
        if sel.any():
            T=int(ps[en[sel]-1].min())
            if m not in best or T<best[m][0]: best[m]=(T,n)
print("smaller than A376187:",[m for m in best if best[m][0]<L[m-1]])
print("equal:",sorted((m,best[m][1]) for m in best if best[m][0]==L[m-1]))
