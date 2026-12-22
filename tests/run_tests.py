#!/usr/bin/env python3
"""Fast consistency tests (about 10 s, no compiler needed).  Run from the repository root:  python3 tests/run_tests.py
Checks that the numbers quoted in the OEIS entry, in data/results.csv and in the tool agree, and recomputes a(1..14) independently."""
import csv, os, subprocess, sys
from math import gcd, exp
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, root)
import primelines as P

ok = True
def check(name, cond):
    global ok
    print(("PASS  " if cond else "FAIL  ") + name); ok &= bool(cond)

rows = list(csv.DictReader(open(os.path.join(root, "data", "results.csv"))))
check("results.csv has n = 1..27", [int(r["n"]) for r in rows] == list(range(1, 28)))
check("results.csv a(n) = DATA for n <= 27", [int(r["a_n"]) for r in rows[:27]] == P.DATA)
check("results.csv intercepts = CINT for n <= 27", [int(r["c"]) for r in rows[:27]] == P.CINT)
check("a(25), a(26), a(27) = 1010, 3368, 2739 are marked exact (exhaustive over all c)", all(r["status"].startswith("exact") for r in rows) and (rows[24]["a_n"], rows[25]["a_n"], rows[26]["a_n"]) == ("1010", "3368", "2739"))
check("gcd(c, n) = 1 for all n <= 27 (FINDINGS.md, Proposition 1)", all(gcd(abs(c), n) == 1 for n, c in enumerate(P.CINT, 1)))
check("the points column of results.csv equals a(n)", all(int(r["points"]) == int(r["a_n"]) for r in rows))

# independent recomputation (plain Python, sympy), the same loop as the PROG line of the OEIS entry
from sympy import primerange
from collections import Counter
def a(n):
    c = Counter(); k = 0
    for p in primerange(2, int(4 * exp(n)) + 1):
        k += 1; c[n * k - p] += 1
    m = max(c.values()); return m, sorted(x for x, v in c.items() if v == m)
got = [a(n) for n in range(1, 15)]
check("a(1..14) from the PROG loop equal DATA", [g[0] for g in got] == P.DATA[:14])
check("best intercepts n = 1..14 equal CINT (ties included for n = 6)", all(c in g[1] and (n != 6 or g[1] == [71, 73]) for n, (g, c) in enumerate(zip(got, P.CINT[:14]), 1)))
check("DATA has 27 terms and its text is short enough for an OEIS DATA field (<= 260 characters)", len(P.DATA) == 27 and len(", ".join(map(str, P.DATA))) <= 260)

r = subprocess.run([sys.executable, os.path.join(root, "primelines.py"), "selftest"], capture_output=True, text=True)
check("primelines.py selftest", r.returncode == 0 and "ALL OK" in r.stdout)
print("\nALL TESTS PASSED" if ok else "\nSOME TESTS FAILED"); sys.exit(0 if ok else 1)
