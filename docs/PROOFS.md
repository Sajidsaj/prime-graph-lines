# What can be proved (computer-assisted; my own argument, NOT peer reviewed)

Notation: a line of slope n through points of the prime graph has points x_1 < ... < x_m (the primes
p = prime(k) = n*k - c).  Let y = x_m - x_1.  Since consecutive indices differ by (x_j - x_i)/n,
the number of primes in (x_1, x_m] equals y/n.

## T1. Finiteness and a span bound (unconditional)
Let a line of slope n have first point x_1 and last point x_1 + y. The primes in (x_1, x_1 + y] are exactly the primes
with index between the two end points, so there are y/n of them.

(a) Classical version. Montgomery & Vaughan, "The large sieve", Mathematika 20 (1973) 119-134, Theorem 2 (p. 121):
pi(x+y) - pi(x) < 2y/ln y for all real x > 0 and all y > 1 (the case k = l = 1 of their statement; also their (1.12)). With y/n primes this gives
y/n < 2y/ln y, i.e. y < e^(2n): every line of slope n has span < e^(2n) and at most e^(2n)/n + 1 points. (The book MNT II only cites this inequality.)

(b) Second, independent proof, used by all computations in this repository (weaker, hence safe). Theorem 19.13 of Montgomery-Vaughan, MNT II (p. 165;
the arithmetic large sieve, due to Montgomery 1968): if Z integers of an interval of length N avoid delta(p) residue classes
mod p for every prime p, then Z <= (N + Q^2)/L with L = sum_{q<=Q} mu^2(q) prod_{p|q} delta(p)/(p - delta(p)), for every Q >= 1.
Apply it to the primes > Q in the window (x_1, x_1 + y] (N = y): the class 0 mod p is empty for every p <= Q, so delta(p) >= 1 and
L >= L(Q) := sum_{q<=Q} mu^2(q)/phi(q) (> ln Q, since mu^2(q)/phi(q) = sum of 1/m over m with radical q, so L(Q) >= H_Q).
At most pi(Q) primes of the window are <= Q, hence  y/n - pi(Q) <= (y + Q^2)/L(Q).  If L(Q) > n this is equivalent to
y <= T(Q) = (pi(Q) + Q^2/L(Q)) / (1/n - 1/L(Q)).  Since L(Q) -> infinity, every n has such a Q, so **every line of slope n has
bounded span Y(n) = floor(min_Q T(Q)) and a(n) <= Y(n)/n + 1: the maximum over the whole prime graph is finite.**
Exact rational values (src/proofs/large_sieve_span_bound.py, no floating point):
| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| Y(n) | 6 | 56 | 451 | 4662 | 41651 | 374396 | 3118759 | 26840126 |
| e^(2n) | 7.4 | 54.6 | 403 | 2981 | 22027 | 162755 | 1202604 | 8886111 |
Y(n) is about 0.8 to 3 times e^(2n) for n <= 8 (the large sieve in this simple form is slightly weaker than the sharp
Montgomery-Vaughan constant 2). Every computation below was re-run with Y(n): the outputs did not change (checked: near cases
n = 3, 4, 5; far chain n = 5, P = 17 gives U = 11 and reach 340 with cap 41651).
Empirical sanity check of (a) (not a proof): src/proofs/sanity_brun_titchmarsh.py found max [pi(x+y)-pi(x)]/(2y/ln y) = 0.64
for all x <= 3e7 and tested y <= 20000.

## T2. a(1) = 2 and a(2) = 3 (whole prime graph)
For n = 1, 2 the sequence p_k - n*k is nondecreasing (k >= 2), so a level set is a run of consecutive primes
with gaps n: 2,3 for n = 1; 3,5,7 for n = 2 (a gap-2 chain of length 4 is impossible mod 3).

## T3. Far-regime bound (computer-assisted)
Let P be a prime and suppose x_1 > P. Every integer x_1 + t (t >= 0) divisible by a prime p <= P is composite, so the
set S of offsets t = x - x_1 of the primes in the window avoids one residue class r_p != 0 (mod p) for every p <= P.
Call A the set of offsets avoiding those classes. The line points are offsets q_0 = 0 < q_1 < ... (multiples of n, all in A),
and for consecutive points |A cap (q_a, q_b)| >= (q_b - q_a)/n - 1. The longest such chain, maximised over all
choices of the classes, is a rigorous upper bound U_far(n,P) for the number of points of any line with x_1 > P.
Window length is bounded either by T1 (the cap Y(n)), or by the periodic density of A (src/proofs/far_bound_periodic.c), or by the span of
the longest chain found at a smaller P (src/proofs/far_bound_capped.c reports it).

Computed (src/proofs/far_bound_periodic.c, src/proofs/far_bound_capped.c):
| n | P | U_far(n,P) |
|---|---|-----------|
| 3 | 11 | 3 |
| 4 | 11 | 8 |
| 5 | 13 | 17 |
| 5 | 17 | 11 |
| 5 | 19 | 10 |
| 5 | 23 | 10 |
| 5 | 29 | 10 |
(n = 6 with P = 17 gives no useful bound: the chain reaches the window cap.)

## T4. Near case
Lines whose first point is <= P have all points <= P + Y(n) by T1 (src/proofs/near.py):
n=3, P=11: max 4;  n=4, P=11: max 7;  n=5, P=29: max 4.

## Consequences (whole prime graph, no search bound)
* a(3) = 4:   explicit line (5,...,23) with 4 points; far <= 3, near = 4.
* a(4) = 8:   explicit 8-point line; far <= 8, near = 7.
* 8 <= a(5) <= 10 (explicit 8-point line; far <= 10, near = 4).

## T5. Why the bound in the sequence definition is needed (conditional)
src/proofs/realize_pattern_n5.py finds an explicit set S of 37 offsets, admissible for every prime, with span 180,
in which 10 indices j satisfy s_j = 5j:
  0, 6, 8, 14, 20, 26, 30, 36, 38, 44, 50, 54, 66, 68, 80, 84, 86, 90, 96, 98, 104, 108, 110, 114, 120, 128, 134, 138,
  140, 146, 150, 156, 164, 168, 170, 174, 180.
Assume the Hardy-Littlewood prime k-tuples conjecture in its quantitative form (Hardy & Littlewood, Acta Math. 44 (1923), Theorem X1, formulas (5.663)-(5.667); there it is a consequence of their Hypothesis X; Theorem X2 says a tuple with a missing residue class modulo every prime is a possible group): for every fixed admissible tuple H' the number of n <= N with
n + h prime for all h in H' is ~ S(H') N/(ln N)^|H'|.  Let H be the 37 offsets above and G the 144 other offsets in [0,180].  Since
1_composite = 1 - 1_prime for numbers > 1, the number of n <= N for which the primes of (n-1, n+180] are exactly the offsets in H equals
sum over J subset of G of (-1)^|J| #{n <= N : n + h prime for all h in H u J}, a finite sum (2^144 terms, constants independent of N), whose
J = empty term is ~ S(H) N/(ln N)^37 and whose other terms are O(N/(ln N)^38). So such windows of 37 consecutive primes occur infinitely often
(no extra conjecture about "the other positions being composite" is needed; the quantitative, not merely qualitative, k-tuples conjecture is needed).
The qualitative form ("infinitely many n", conjecture (B) of Hensley & Richards, Acta Arith. 25 (1974) 375-391) is not enough for this inclusion-exclusion step. Hensley-Richards use (B) only to compare maxima (rho = rho*) and prove that (B) is incompatible with the old conjecture pi(x+y) <= pi(x)+pi(y); that is the same phenomenon, but our line count needs the primes of the window to be exactly the pattern.
Every such window gives a line of slope 5 with 10 points, at astronomically large x. So conjecturally a(5) = 10 over the whole prime graph, while the largest line with
prime(k) <= 4*exp(5) has 8 points. The OEIS sequence is therefore defined with the bound prime(k) <= 4*exp(n).
Numerical sanity check: for n = 4 and 5 the best line with all primes in [10^8, 10^9] has only 5 and 4 points.

## Reproduce
(from the repository root; `make build` compiles the C programs into `build/`; times measured on 2 cores)
```
gcc -O3 -march=native -fopenmp -o far2 src/proofs/far_bound_periodic.c
./far2 3 11 ; ./far2 4 11 ; ./far2 5 13                 # U_far = 3, 8, 17 (seconds)
gcc -O3 -march=native -fopenmp -o far3 src/proofs/far_bound_capped.c
./far3 5 17 41651 ; ./far3 5 19 600 ; ./far3 5 23 280 ; ./far3 5 29 250     # U_far = 11 (reach 340), 10 (reach 270), 10 (reach 240), 10; P=29 takes ~5 minutes
python3 src/proofs/near.py 3 11 ; python3 src/proofs/near.py 4 11 ; python3 src/proofs/near.py 5 29      # 4, 7, 4 (span caps Y(n) built in; seconds)
python3 src/proofs/large_sieve_span_bound.py            # Y(n), exact fractions (about 10 s)
python3 src/proofs/realize_pattern_n5.py                # the 37-offset admissible pattern with 10 line points (1 s)
python3 src/proofs/cpsat_pattern.py 5 250 60            # n Y seconds; needs ortools: OPTIMAL 10 (7 s)
python3 src/proofs/sanity_brun_titchmarsh.py            # empirical check of pi(x+y) < 2y/ln y (about 90 s)
```
(far3 arguments: n, P, window cap; the cap must be a proven span bound: Y(n) of T1, or the 'largest reachable chain
position' printed by the previous run with smaller P.)

## Checks of the proof code itself
* src/proofs/test_far_dp.py: the chain DP equals a brute-force maximum over all subsets for 400 random toy cases (0 mismatches).
* src/proofs/independent_far_check.py: a separate pure-Python implementation (exact fractions) reproduces U_far(3, 11) = 3 and U_far(4, 11) = 8.
* src/proofs/independent_far_check_capped.py n P Ycap (numpy, quadratic DP vectorised over all class tuples, different indexing from the C code; e.g. `3 11 451`, `4 11 4662`, `5 17 1000`, `5 19 600`):
  reproduces U_far(3,11)=3, U_far(4,11)=8 (caps Y(3), Y(4)), U_far(5,17)=11 with largest chain position 340 (window 1000),
  and U_far(5,19)=10 with largest chain position 270 (window 600). The steps P = 23 and P = 29 rest on the C program only.
* The C and Python versions use different code paths (sieve-built sets / Fenwick tree vs. list comprehensions / quadratic DP).

## Status for n <= 6 over the whole prime graph (no search bound)
| n | rigorous | conditional on the strong prime k-tuples conjecture (Hardy-Littlewood/Gallagher form) |
|---|----------|------|
| 1 | a = 2 (T2) | - |
| 2 | a = 3 (T2) | - |
| 3 | a = 4 (T3, T4) | - |
| 4 | a = 8 (T3, T4) | - |
| 5 | 8 <= a <= 10 | a = 10 (the upper bound is attained by an admissible pattern; CP-SAT (src/proofs/cpsat_pattern.py) finds OPTIMAL 10 for windows <= 250) |
| 6 | a >= 20 only | a >= 38: src/proofs/cpsat_pattern.py gives an admissible 71-element set with span 420 and 38 line points (checked independently: admissible for every prime, 38 indices j with s_j = 6j) |
Why n = 5, 6 cannot be settled: deciding them is equivalent to deciding whether certain exact prime constellations (37 and 71 consecutive primes in a fixed admissible pattern) occur, which is open.
For n = 6 the relaxation of T3 gives no usable upper bound (n divisible by 2*3 leaves all multiples of 6 admissible modulo 2 and 3).

## Convex hull (Pomerance 1979, McNew 2018)
c_hull(n) := max_k (n*k - prime(k)) is the support function of the lower convex hull of the prime graph; every line prime(k) = n*k - c has c <= c_hull(n).
It is bound-free and exactly computable: by Rosser-Schoenfeld (Illinois J. Math. 6 (1962), Theorem 2, inequality (3.4), p. 69), pi(x) < x/(ln x - 3/2) for x > e^(3/2), so n*pi(x) - x < 0 for x > e^(n+3/2) and the maximum is attained below e^(n+1.5) (for n >= 2).
n = 1..24: -1, 1, 5, 13, 37, 83, 194, 469, 1111, 2743, 6698, 16379, 40543, 101251, 254053, 640483, 1622840, 4133371, 10578367, 27130829, 69814219, 180215047, 466362424, 1209473911 (hull of all primes <= 1.3e11; e^(24+1.5) = 1.19e11 < 1.3e11, so n <= 24 is covered by the Rosser-Schoenfeld argument; see data/convex_hull_check.txt). Asymptotics (Theorem A) and the structure of the numbers are in FINDINGS.md.
(The same values for n = 25..27, 3143634039, 8186375345, 21356572033, are proved in docs/PROOF_A232879.md.) The best line of slope n lies close below this support line: c_hull(n) - c(n) = 0, 0, 1, 2, 9, 12, 15, 40, 50, 140, 201, 412, 718, 2352, 479, 1892, 1593, 1242, 11823, 2418, 12366, 24004, 18791, 34572, 188028, 66514, 65390 (n = 1..27), about 0.1 to 2.2 times sqrt(exp(n)).

## Audit: what each result rests on (read this before quoting anything above)
1. Span bound (T1). Two independent routes, both from published theorems: (a) Theorem 2 of Montgomery-Vaughan 1973 (p. 121),
   span < e^(2n); (b) Theorem 19.13 of Montgomery-Vaughan MNT II (p. 165) plus two lines of algebra and the numbers L(Q), pi(Q) (exact fractions,
   src/proofs/large_sieve_span_bound.py), span <= Y(n). All computations use the larger of the two, Y(n). Nothing else is assumed.
2. Coverage. Every line with at least 2 points has a first point x_1, a prime. Either x_1 <= P (near case, T4) or x_1 > P (far case, T3). No third case.
3. Far case, the sieve relaxation. For x_1 > P prime and every prime p <= P, the class t = -x_1 (mod p) is nonzero (x_1 is not divisible by p)
   and no prime of the window lies in it (the entry would be divisible by p and > p). So the primes of the window lie in A, the set avoiding one
   nonzero class per prime. For p = 2 the class is forced (t odd offsets excluded). All tuples (r_p) with 1 <= r_p <= p-1 are enumerated.
4. Far case, the chain condition. Line points have prime(k) = n k - c, so offsets differ by multiples of n; two consecutive line points at offsets
   a < b with index difference (b-a)/n have exactly (b-a)/n - 1 primes strictly between them, all in A. So |A cap (a,b)| >= (b-a)/n - 1. The DP
   maximises the length of such chains: an upper bound for the true count (relaxation: primality is replaced by membership in A).
5. Cap chain. The largest reachable chain position found with parameter P_old bounds the span of every line with x_1 > P_old, hence of every
   line with x_1 > P_new >= P_old. So a run at P_new may use that value (or any larger number) as its window cap.
   n = 5: P=17 (cap 41651) -> reach 340 -> P=19 (cap 600) -> reach 270 -> P=23 (cap 280) -> reach 240 -> P=29 (cap 250) -> U = 10.
6. Code correctness. DP vs brute force on 400 toy cases (0 mismatches); independent numpy implementation (see above) agrees for
   (3,11), (4,11), (5,17), (5,19); P=23 and P=29 not independently recomputed (36.5 million and 1.0 billion tuples).
7. Nothing here depends on a conjecture except T5 (the statement that a(5) = 10 and a(6) >= 38 over the whole graph is conditional on the
   Hardy-Littlewood prime k-tuples conjecture in quantitative form). Rigorous results: a(1..4) and 8 <= a(5) <= 10 (whole graph).
8. Limits. n = 6: the relaxation gives no bound at P <= 19 because the density of A, prod_{p<=P} (1 - 1/p), is 0.171 at P = 19, still above
   1/6; at P = 23 it is 0.164 (36.5 million tuples, each needing a window up to Y(6) = 374396), not attempted. Unfinished, not "impossible".
9. This is computer-assisted work by the author, not peer reviewed. The proof code is in src/, every number can be recomputed.
The hull computation itself was checked: src/crosschecks/convex_hull.c builds the hull of all primes <= 2e9; the numbers of hull vertices ('convex primes') up to 10^1..10^9 are 3, 6, 12, 22, 36, 65, 121, 223, 413, exactly the table of McNew (2018, Section 5), and the 19 values c_hull(1..19) above are reproduced (data/convex_hull_check.txt).
McNew's Lemma 2.1 says the hull edge after the vertex (m, p_m) has slope log m + log log m + o(1); a support line of slope n therefore touches the hull near p = e^n (computed: p/e^n between 0.8 and 1.1 for n = 7..19), the same place where the best lines of slope n live.
