#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Sajid Khan Hussain
"""hull_spectrum_figure - picture for docs/ZEROS.md: theta(s) of the prime-graph hull and its Fourier spectrum against the zeros of zeta.

usage: python3 src/structure/hull_spectrum_figure.py [THETA_FILE] [OUT_PNG] [SMAX_LABEL]
needs data/hull_theta_s.txt (written by hull_spectrum.py) and data/zeta_zeros_cache.txt; needs numpy, matplotlib."""
import sys, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here))
TF = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "data", "hull_theta_s.txt")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "docs", "img", "hull_spectrum.png")
LABEL = sys.argv[3] if len(sys.argv) > 3 else "2e9"
s, th = np.loadtxt(TF, unpack=True)
G = np.array([float(t) for t in open(os.path.join(root, "data", "zeta_zeros_cache.txt")).read().split()])[:8]
RHO = 0.5 + 1j * G
BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
J = 3
C = -2.0 * np.real(np.exp(1j * np.outer(s, G[:J])) / RHO[:J]).sum(axis=1)
X = np.column_stack([np.ones_like(s)] + [f(G[j] * s) for j in range(J) for f in (np.cos, np.sin)])
fit = X @ np.linalg.lstsq(X, th, rcond=None)[0]
C0 = C + (th.mean() - C.mean())                              # theory part with the constant (mean excess of the maximum) put in by hand
y = th - th.mean(); win = np.hanning(len(s)); yw = y * win
om = np.arange(2.0, 46.0, 0.02); amp = np.array([abs(np.sum(yw * np.exp(-1j * w * s))) * 2 / np.sum(win) for w in om])
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 7.6), dpi=160, gridspec_kw={"height_ratios": [1, 1.05], "hspace": 0.42})
for a in (a1, a2):
    a.grid(color=GRID, lw=0.8); a.set_axisbelow(True)
    for k in ("top", "right"): a.spines[k].set_visible(False)
a1.plot(s, th, color=BLUE, lw=1.2)
a1.plot(s, C0, color=ORANGE, lw=1.6)
a1.set_xlim(s[0], s[-1] + 1.6); a1.set_ylim(-0.46, 0.92)
a1.text(s[-1] + 0.1, 0.05, "theta(s)\nactual, from the\nhull of primes\n<= %s" % LABEL, color=BLUE, fontsize=8.5, va="top")
a1.text(s[-1] + 0.1, C0[-1] + 0.14, "first 3 zeros\nof zeta, plus a\nconstant", color=ORANGE, fontsize=8.5, va="bottom")
a1.set_xlabel("slope s (real)"); a1.set_ylabel("theta(s)   [unit e^(s/2)]")
a1.set_title("Distance of the support line of the prime graph from n*R(e^n) - e^n", loc="left", fontsize=10.5, color=INK)
a2.plot(om, amp, color=BLUE, lw=1.2)
pred = 2 / np.abs(RHO)
for j in range(8):
    a2.axvline(G[j], color=MUTED, lw=0.8, ls=(0, (2, 3)))
    a2.text(G[j], 0.153, "%.2f" % G[j], ha="center", va="center", fontsize=7.5, color=MUTED, bbox=dict(fc="white", ec="none", pad=1.2))
a2.plot(G, pred, "o", ms=5.5, mfc="none", mec=ORANGE, mew=1.6)
a2.set_xlim(2, 46); a2.set_ylim(0, 0.16)
a2.text(2.6, 0.138, "blue: spectrum of theta(s),\ns = %.0f .. %.1f (Hann window)" % (s[0], s[-1]), color=BLUE, fontsize=8.5, va="top")
a2.text(2.6, 0.108, "orange circles: amplitude\n2/|rho| predicted by the\nexplicit formula at each zero", color=ORANGE, fontsize=8.5, va="top")
a2.set_xlabel("frequency omega  (dotted lines: imaginary parts of the first zeros of zeta)"); a2.set_ylabel("amplitude   [unit e^(s/2)]")
a2.set_title("Fourier spectrum of theta(s)", loc="left", fontsize=10.5, color=INK)
os.makedirs(os.path.dirname(OUT), exist_ok=True); fig.savefig(OUT, facecolor="white", bbox_inches="tight"); print("wrote", OUT)
