# Empirical sanity check (NOT a proof) of pi(x+y)-pi(x) <= 2y/ln y for y>1 over all x<=X, y<=Ymax.
import numpy as np, math
X=3*10**7
s=np.ones(X+1,dtype=bool); s[:2]=False
for i in range(2,int(X**.5)+1):
    if s[i]: s[i*i::i]=False
c=np.cumsum(s)
worst=0; arg=None
for y in list(range(2,400))+list(range(400,20001,37)):
    d=c[y:]-c[:-y]           # pi(x+y)-pi(x), x=0..X-y
    m=int(d.max()); r=m/(2*y/math.log(y))
    if r>worst: worst=r; arg=(y,m,int(d.argmax()))
print("max over tested (x<=3e7, y<=20000) of [pi(x+y)-pi(x)]/(2y/ln y) =",round(worst,4)," at (y,count,x)=",arg)
