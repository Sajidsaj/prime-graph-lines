import random, sys
from sympy import primerange
n=5; Y=280
tuples=["2:1 3:1 5:2 7:4 11:1 13:9 17:7 19:2 23:1","2:1 3:2 5:3 7:1 11:6 13:2 17:3 19:18 23:2","2:1 3:1 5:3 7:4 11:10 13:8 17:1 19:3 23:5"]
def build(tp):
    r={int(a):int(b) for a,b in (x.split(':') for x in tp.split())}
    A=[all(t%p!=r[p] for p in r) for t in range(Y+1)]
    return A
def chain(A):
    C=[0]*(Y+1); c=0
    for t in range(Y+1):
        c+=A[t]; C[t]=c
    dp={0:(1,None)}
    qs=[q for q in range(0,Y+1,n) if A[q]]
    for b in qs:
        if b==0: continue
        best=(0,None)
        for a,(v,_) in dp.items():
            if a<b and C[b-1]-C[a]>=(b-a)//n-1 and v+1>best[0]: best=(v+1,a)
        if best[0]: dp[b]=best
    b=max(dp,key=lambda q:dp[q][0]); ch=[]
    while b is not None: ch.append(b); b=dp[b][1]
    return ch[::-1],C
def admissible(S):
    for p in primerange(2,Y+2):
        if len({s%p for s in S})==p: return False
    return True
random.seed(1)
for tp in tuples:
    A=build(tp); ch,C=chain(A); print("chain",ch,len(ch))
    for trial in range(200000):
        S={0}
        for a,b in zip(ch,ch[1:]):
            need=(b-a)//n-1; pool=[t for t in range(a+1,b) if A[t]]
            S.update(random.sample(pool,need)); S.add(b)
        if admissible(S):
            Ss=sorted(S); pts=[j for j,s in enumerate(Ss) if s==n*j]
            print("ADMISSIBLE pattern found; |S|=",len(Ss),"points on line:",len(pts),"span",Ss[-1]); print(Ss); sys.exit(0)
    print("no admissible realization found for this tuple")
