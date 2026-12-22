"""compare_exact.py - compare an exact count profile (output of src/search/profile_dump.c) with the zeros-only model of profile_theory.py.
   usage:  python3 src/structure/compare_exact.py N profile_dump_output.txt[.gz]      (the three scans are in data/profile_scans/profile_n25.txt.gz, _n26, _n27)
   (profile_dump output: first line 'MAXH <max n*k-p> at p=.. k=..', then 'c count' lines for every level with count > 0)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, numpy as np
from math import gcd, exp
import profile_theory as PT
n = int(sys.argv[1]); fn = sys.argv[2]
import gzip
chull = int((gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn)).readline().split()[1]); en2 = exp(n/2)
d = np.loadtxt(fn, skiprows=1, dtype=np.int64)
c = d[:,0]; m = d[:,1]
print("n=%d  c_hull = %d (MAXH line);  levels with count>0: %d" % (n, chull, len(c)))
j = int(np.argmax(m)); mx = m[j]; where = c[m == mx]
print("max count over c in [%d, %d]: %d at c = %s  (depth c_hull - c = %s, in e^(n/2): %s)" % (c[0], c[-1], mx, list(where), [int(chull - x) for x in where], ["%.3f" % ((chull - x) / en2) for x in where]))
srt = np.argsort(-m)[:8]; print("top levels:", [(int(c[i]), int(m[i]), int(chull - c[i])) for i in srt])
lv, ms, pk, gmax, phi = PT.ridge(n)
# model smoothed values at the ridge peaks and the real smoothed counts there
w = 5*phi
levels = np.arange(chull - int(3*en2), chull + 1)
real = np.zeros(len(levels)); 
idx = c - levels[0]; ok = (idx >= 0) & (idx < len(levels)); real[idx[ok]] = m[ok]
adm = np.array([gcd(int(x), n) == 1 for x in levels])
mu_lv, mu = PT.mu_profile(n)[:2]
mod = np.interp(levels, mu_lv, mu)
print("correlation level by level on [c_hull - 3 e^(n/2), c_hull], admissible levels (%d): %.3f; mean real %.2f mean model %.2f" % (adm.sum(), np.corrcoef(real[adm], mod[adm])[0,1], real[adm].mean(), mod[adm].mean()))
k1 = np.ones(w)/w
rs = np.convolve(real[adm], k1, mode='same'); mss = np.convolve(mod[adm], k1, mode='same'); L = levels[adm]
print("smoothed (%d levels) correlation %.3f; smoothed real maximum %.1f at depth %d; smoothed model maximum %.1f at depth %d" % (w, np.corrcoef(rs[w:-w], mss[w:-w])[0,1], rs[w:-w].max(), chull - L[int(np.argmax(rs[w:-w]))+w], mss[w:-w].max(), chull - L[int(np.argmax(mss[w:-w]))+w]))
print("model ridge peaks (c, depth, height) and real smoothed value at the same place:")
for i in pk[:5]:
    cc = lv[i]; kk = int(np.argmin(abs(L - cc)))
    print("   c=%d depth %d  model %.1f   real smoothed %.1f  real max within +-%d levels: %d" % (cc, chull - cc, ms[i], rs[kk], 2*phi*3, int(real[(abs(levels - cc) <= 6*phi)].max())))
a_real = mx; jj = pk[0]
print("ratio a / mu(top peak) = %.2f ; a / mu at the real argmax = %.2f" % (a_real / ms[pk[0]], a_real / mss[int(np.argmin(abs(L - where[0])))]))
