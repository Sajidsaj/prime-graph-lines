#!/usr/bin/env python3
"""Summarise random_model.c output (lines: n mode rep best clip) against the true a(n)."""
import sys, collections, statistics as st
from math import exp, floor
from sympy import totient
a = [2,3,4,8,8,20,12,31,25,52,27,79,50,102,93,117,121,391,141,558,587,1069,503,2572]
lower = {25:1010, 26:3368}   # lower bounds only
files = sys.argv[1:]
for fn in files:
    D = collections.defaultdict(list)
    for line in open(fn):
        t = line.split()
        if len(t) == 5: D[int(t[0])].append(int(t[3]))
    print(f"== {fn}")
    print("n phi  reps  sim_mean sim_median  sim_sd  [min,max]   true_a  rank(true)  K_sim=mean*phi/e^(n/3)  K_true")
    for n in sorted(D):
        v = sorted(D[n]); ph = int(totient(n)); mean = st.mean(v); sd = st.pstdev(v)
        ta = a[n-1] if n <= 24 else lower[n]
        rank = sum(1 for x in v if x < ta)/len(v)
        flag = "" if n <= 24 else " (>=)"
        print(f"{n:2d} {ph:3d} {len(v):4d} {mean:9.1f} {st.median(v):9.1f} {sd:8.1f} [{v[0]},{v[-1]}] {ta:7d}{flag} {rank:6.2f}   {mean*ph/exp(n/3):6.2f}   {ta*ph/exp(n/3):6.2f}")
