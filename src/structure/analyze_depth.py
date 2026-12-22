#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""analyze_depth - compare the depth delta(n) = c_hull(n) - c(n) of the real primes with the random models.

usage: python3 src/structure/analyze_depth.py [depth_file ...]
       default files: data/random_model/depth_independent.txt  data/random_model/depth_sieved_z23.txt  data/random_model/ties_independent.txt
Each line of a file: n mode_or_z rep best clipped depth [ties]   (output of random_model_depth / random_model_sieved_depth).
For every n present, prints the model quantiles of depth/exp(n/2), the real value, and the lower-tail probability
P(model <= real) = (#{sims <= real} + 1/2)/(#sims + 1).  Per file the lower-tail probabilities of the even n are combined with Fisher's
method (assumes independence between different n; this is a rough summary, the single-n values are the data).
This is a comparison with MODELS, not a proof; see docs/C_SEQUENCE.md, Section 3.4."""
import sys, os
from math import exp, log, factorial
from collections import defaultdict

CINT = [-1, 1, 4, 11, 28, 71, 179, 429, 1061, 2603, 6497, 15967, 39825, 98899, 253574, 638591, 1621247, 4132129,
        10566544, 27128411, 69801853, 180191043, 466343633, 1209439339]
CHULL = [-1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371,
         10578367, 27130829, 69814219, 180215047, 466362424, 1209473911]
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

def chi2_sf_even(x, df):                     # survival function of chi-square with even df = 2k
    k = df // 2; t = x / 2
    return exp(-t) * sum(t ** i / factorial(i) for i in range(k))

def main():
    files = sys.argv[1:] or [os.path.join(ROOT, "data", "random_model", f) for f in ("depth_independent.txt", "depth_sieved_z23.txt", "ties_independent.txt")]
    for fn in files:
        d = defaultdict(list); tie = defaultdict(list)
        for line in open(fn):
            f = line.split()
            if len(f) >= 6:
                d[int(f[0])].append(int(f[5]) / exp(int(f[0]) / 2))
                if len(f) >= 7: tie[int(f[0])].append(int(f[6]) > 1)
        print("file", os.path.relpath(fn, ROOT))
        print("  n  sims | model depth/exp(n/2): mean median q10 q90 | real | P(model <= real)")
        ps = []
        for n in sorted(d):
            x = sorted(d[n]); real = (CHULL[n - 1] - CINT[n - 1]) / exp(n / 2)
            p = (sum(1 for v in x if v <= real) + 0.5) / (len(x) + 1)
            q = lambda t: x[min(len(x) - 1, int(t * len(x)))]
            print("  %2d %5d | %6.3f %6.3f %6.3f %6.3f | %5.3f | %.3f" % (n, len(x), sum(x) / len(x), x[len(x) // 2], q(.1), q(.9), real, p))
            if n % 2 == 0 and n >= 10: ps.append(p)
        if len(ps) >= 2:
            F = -2 * sum(log(p) for p in ps)
            print("  Fisher combination over the %d even n: chi2 = %.2f, df = %d, P = %.4f" % (len(ps), F, 2 * len(ps), chi2_sf_even(F, 2 * len(ps))))
        if tie:
            print("  fraction of replicates whose maximum level is not unique (real sequence: n = 6 and 16, 2 of the 19 values n = 6..24):",
                  ", ".join("n=%d: %.3f" % (n, sum(v) / len(v)) for n, v in sorted(tie.items())))
        print()

if __name__ == "__main__":
    main()
