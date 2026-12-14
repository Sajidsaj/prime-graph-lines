"""Compare the intercept c(n) of the best line with n*R(exp(n)) - exp(n) (R = Riemann's prime counting function)."""
import mpmath as mp
from sympy import mobius
mp.mp.dps = 40
C=[-1,1,4,11,28,71,179,429,1061,2603,6497,15967,39825,98899,253574,638591,1621247,4132129,10566544,27128411,69801853,180191043,466343633,1209439339,3143446011,8186308831]
def R(x):
    s=mp.mpf(0)
    for k in range(1,200):
        m=int(mobius(k))
        if m==0: continue
        t=x**(mp.mpf(1)/k)
        if t<2: break
        s+=m*mp.li(t)/k
    return s
for n in range(6,27):
    x=mp.e**n; pred=n*R(x)-x
    print(n,C[n-1],mp.nstr(pred,12),mp.nstr(C[n-1]-pred,6),mp.nstr((C[n-1]-pred)/mp.sqrt(x),4))
