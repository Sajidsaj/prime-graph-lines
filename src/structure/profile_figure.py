#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""profile_figure - picture for docs/PROFILE.md: exact count profile m_n(c) (from src/search/profile_dump.c) against the zeros-only model mu_n(c) of profile_theory.py.

usage: python3 src/structure/profile_figure.py N profile_dump_output.txt [OUT_PNG]
Upper panel: running mean of the real counts and of the model over 100 admissible levels, against depth below the support line (c_hull - c, unit e^(n/2)); the best line is marked.
Lower panel: the real counts level by level in a window of +-1200 levels around the best line, with the model value (grey line).   needs numpy, scipy, matplotlib."""
import os, sys
from math import gcd, exp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here)); sys.path.insert(0, here)
import profile_theory as PT
n = int(sys.argv[1]); fn = sys.argv[2]; OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.join(root, "docs", "img", "profile_n%d.png" % n)
import gzip
chull = int((gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn)).readline().split()[1]); en2 = exp(n / 2)
d = np.loadtxt(fn, skiprows=1, dtype=np.int64); c = d[:, 0]; m = d[:, 1]
levels = np.arange(chull - int(3 * en2), chull + 1)
real = np.zeros(len(levels)); idx = c - levels[0]; ok = (idx >= 0) & (idx < len(levels)); real[idx[ok]] = m[ok]
adm = np.array([gcd(int(x), n) == 1 for x in levels])
mu_lv, mu = PT.mu_profile(n)[:2]; mod = np.interp(levels, mu_lv, mu)
w = 100; k1 = np.ones(w) / w; L = levels[adm]
rs = np.convolve(real[adm], k1, mode="same"); ms = np.convolve(mod[adm], k1, mode="same")
depth = (chull - L) / en2
cbest = int(c[np.argmax(m)]); mbest = int(m.max())
BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 7.6), dpi=160, gridspec_kw={"height_ratios": [1, 1], "hspace": 0.40})
for a in (a1, a2):
    a.grid(color=GRID, lw=0.8); a.set_axisbelow(True)
    for kk in ("top", "right"): a.spines[kk].set_visible(False)
sl = slice(w, -w)
a1.plot(depth[sl], rs[sl], color=BLUE, lw=1.3); a1.plot(depth[sl], ms[sl], color=ORANGE, lw=1.6)
a1.axvline((chull - cbest) / en2, color=MUTED, lw=0.9, ls=(0, (2, 3)))
a1.text((chull - cbest) / en2 + 0.03, a1.get_ylim()[1] * 0.97, "best line: c = %d, a = %d" % (cbest, mbest), fontsize=8.5, color=MUTED, va="top")
a1.invert_xaxis() if False else None
a1.set_xlabel("depth below the support line,  (c_hull - c) / e^(n/2)"); a1.set_ylabel("points per line (mean of 100 levels)")
a1.set_title("n = %d: real counts (blue) and the model made from the zeros of zeta alone (orange)" % n, loc="left", fontsize=10.5, color=INK)
a1.text(0.99, 0.96, "blue: all primes\norange: first 2000 zeros,\nno primes used", transform=a1.transAxes, ha="right", va="top", fontsize=8.5, color=MUTED)
W2 = 12000
lo, hi = cbest - W2, cbest + W2
sel = (levels >= lo) & (levels <= hi) & adm
a2.plot(levels[sel] - cbest, real[sel], ".", color=BLUE, ms=1.8, alpha=0.5)
a2.plot(levels[sel] - cbest, mod[sel], color=ORANGE, lw=1.8)
rs20 = np.convolve(real[adm], np.ones(20) / 20, mode="same"); L20 = levels[adm]; s20 = (L20 >= lo) & (L20 <= hi)
a2.plot(L20[s20] - cbest, rs20[s20], color=INK, lw=1.0)
a2.axvline(0, color=MUTED, lw=0.9, ls=(0, (2, 3)))
a2.set_xlim(-W2, W2)
a2.set_xlabel("intercept c minus the best intercept (%d)" % cbest); a2.set_ylabel("points on the line n*k - p_k = c")
a2.set_title("near the best line, level by level (blue dots; black: mean of 20 levels; orange: model)", loc="left", fontsize=10.5, color=INK)
os.makedirs(os.path.dirname(OUT), exist_ok=True); fig.savefig(OUT, facecolor="white", bbox_inches="tight"); print("wrote", OUT)
