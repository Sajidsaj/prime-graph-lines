# Where the lines of this sequence come from (credit)

The lines counted by a(n) - integer slope n, points close to x = exp(n), where the tangent of y = li(x) has slope n - are the lines used by C. Pomerance (Math. Comp. 33 (1979), Theorem 4.1)
to prove that the prime number graph contains k collinear points for every k, and by Kominers-Mrazovic-Pomerance-Sole (arXiv:2605.22752, proofs of Theorems 3 and 5) in the case (b, a) = (1, 0)
of their Farey construction. What this repository adds is the exact computation of the maximum number of points on such a line for n <= 27 (with the bound prime(k) <= 4 exp(n)), the proof that
a(1..4) hold over the whole graph and 8 <= a(5) <= 10 there, and the numerical evidence (see README.md). Known lower bounds for a(n): at least n/10 for large n (Pomerance), and by the KMPS argument about e^(n/4)/n^(3/2)
under RH (my reading, see REFERENCES.md). Our data a(24) = 2572 is far above these, as expected.

# How this sequence relates to other problems on the prime number graph (honest status)

No new theorem about these problems is claimed. What follows says what is known, what connects to a(n), and what our tools do or do not give.

## Line covering, L(n)  (Pomerance 1979; Kominers-Mrazovic-Pomerance-Sole 2026; OEIS A373813)
L(n) = minimum number of lines needed to cover the first n points (k, prime(k)). The exact values are the OEIS sequence A373813 and were computed with a
certified exact solver (J. G. Mikkelsen, see REFERENCES.md). Our method is not needed there and gives nothing new for it.
Link: the lines used by such covers are the same lines counted by A376187/A376188 and by a(n) (slope n integer is a special case).

## Maximum collinear points among the first n points, B(n)
B(N) >= m exactly when the smallest possible last prime of a line with m prime points (A376188(m)) is <= prime(N). So B is the inverse function of
A376188, and A376187/A376188 are rigorous over the whole graph for the values listed. a(n) is a different, slope-restricted and bounded quantity:
it fixes the slope n (integer) and the range prime(k) <= 4 exp(n). Our integer-slope search reproduced all 44 terms of A376187 (m = 2..45) and 24 further
listed values (src/crosschecks/crosscheck_A376187*.py), but we do not claim a method for B(n) itself. The best known general bounds are in the Kominers et al. paper
(unconditional and under RH); they are not improved here.

## Consecutive primes in arithmetic progression (CPAP)
k consecutive primes p_j, ..., p_{j+k-1} in AP with difference d are a line of slope d with k points on consecutive indices, so a(d) >= (longest CPAP with
difference d). Our lines are the generalisation in which indices may be skipped. Elementary bound: if q is a prime not dividing d and the AP has k >= q terms
with first term > k, then one of the first q terms is divisible by q, contradiction; hence k < (smallest prime not dividing d). (Dubner et al. 2002, eq. (2.2), state the same: d = 30 for k = 5, 6; 210 for k = 7..10; 2310 for k = 11, 12; 30030 for k = 13..16;
the values 6 (d = 30, Lander-Parkin 1967) and 10 (d = 210, Dubner et al.) are attained.) Our sieve relaxation (PROOFS.md T3) reduces to this classical argument when no primes may lie between
two chain points, so it gives nothing new for CPAP.

## Convex hull of the prime graph (Pomerance 1979, McNew 2018)
c_hull(n) = max_k (n k - prime(k)) is the support function of the lower convex hull; see the table at the end of PROOFS.md. The hull computation was validated against McNew's table of convex primes (exact match for all x = 10^1..10^11, data/convex_hull_check.txt; the 10^10 and 10^11 values 756 and 1409 come from a run over all primes <= 1.3e11). The best line of slope n lies just below the
support line (c_hull - c is 0.1 to 2.2 times sqrt(e^n) for n <= 24) and typically the support line touches the graph in a single point, while the best line collects hundreds
or thousands of points. This comparison is numerical.
For n = 1, 2, 3, 4, 11, 16, 20, 24 (and no other n <= 24) the support line of slope n touches two hull vertices, i.e. the hull has an edge of slope exactly n (n = 16: consecutive primes 8787901, 8787917; n = 24: consecutive primes 26554262369, 26554262393). The asymptotics of c_hull(n) (Theorem A), the location of the best line, and the size law for a(n) are in FINDINGS.md.

## What the bound-based method does give
(1) a self-contained finiteness and span bound for lines of every fixed integer slope (T1, via the large sieve);
(2) a sieve-relaxation upper bound for lines far from the origin, which closes the problem for n = 1..4 and brackets n = 5 as 8 <= a <= 10 (T3, T4);
(3) an explanation why the bound prime(k) <= 4 exp(n) is part of the sequence definition (T5, conditional on Hardy-Littlewood).
It does not settle n >= 6 over the whole graph.
