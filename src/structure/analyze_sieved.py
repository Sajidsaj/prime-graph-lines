#!/usr/bin/env python3
"""Summarise sieved_sweep.txt (lines: n z rep best clipped) against the computed a(n).
usage: python3 analyze_sieved.py [path/to/sieved_sweep.txt]"""
import sys, os, collections, statistics as st
A = {18: 391, 20: 558, 21: 587, 22: 1069, 24: 2572}      # computed values a(n) (exhaustive, see data/results.csv)
here = os.path.dirname(os.path.abspath(__file__))
fn = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "..", "data", "random_model", "sieved_sweep.txt")
D = collections.defaultdict(list)
for line in open(fn):
    t = line.split()
    if len(t) == 5: D[(int(t[0]), int(t[1]))].append(int(t[3]))
print("n   z  reps   mean     sd     se   true/mean  share of sims >= true   (z=1: only primes dividing n sieved; z=23: all primes <= 23 sieved)")
for (n, z), v in sorted(D.items()):
    m = st.mean(v); sd = st.stdev(v); se = sd/len(v)**.5
    print(f"{n:2d} {z:3d} {len(v):4d} {m:8.1f} {sd:6.1f} {se:6.1f}   {A[n]/m:5.2f}      {sum(x >= A[n] for x in v)/len(v):5.2f}")
print("\nrelative increase of the mean, z=23 versus z=1:")
for n in sorted({k[0] for k in D}):
    print(f"  n={n}: {st.mean(D[(n,23)])/st.mean(D[(n,1)])-1:+.1%}")
