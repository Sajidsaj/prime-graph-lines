# References

## Origin of the lines counted by a(n)
* C. Pomerance, "The prime number graph", Math. Comp. 33 (1979), no. 145, 399-408.
  **Theorem 4.1** (p. 403-404): for every k there are k collinear points on the prime number graph. The proof works in the inverse graph {(p_n, n)}: with u = e^k and v = u + u/log u it takes
  the parallelogram T between x = u, x = v and the two lines of slope 1/k through (u, li(u) + 2u/log^4 u) and (u, li(u) - 3u/log^4 u), and the lines of slope 1/k through lattice points of T,
  i.e. k*y - x = C, i.e. p_n = k*n - C. These are exactly the lines of integer slope k "tangent" to li at e^k that the sequence a(n) counts. By the pigeonhole principle one of them has at least k/10 points
  for all large k. So a(n) >= n/10 for all large n, unconditionally, and a(n) is unbounded. (Reading of the argument: the points used satisfy u <= p_n <= v < 2u < 4 exp(n), inside the range of the definition.)
  Also in this paper: convex hull of the graph (Section 2), conjectures (Section 5), the remark that the Hardy-Littlewood pi(x+y) conjecture "is now in disrepute (Hensley and Richards)".
* S. D. Kominers, R. Mrazovic, C. Pomerance, P. Sole, "Lines in the prime number graph", arXiv:2605.22752v3 (1 June 2026).
  Proof of Theorem 3 and Theorem 5 use lines of slope 1/log u = b/(bk+a) through the parallelogram around li near u = e^(k+a/b); the case (b,a) = (1,0) gives the integer slopes k used here. Theorem 5: B(n) >= c1 sqrt(n/R(n))/log n
  (R = error term of the prime number theorem); under RH B(n) >> n^(1/4)/(log n)^(3/2). Theorem 6: B(n) = O(sqrt(n R(n))). Theorem 3: L(n) = O(n^(3/4) R(n)^(1/4)/(log n)^(1/2)). L(n)B(n) >= n.
  My reading (not stated in the paper in this form): the same argument gives a(n) >> sqrt(e^n/R(e^n))/n, which is about e^(n/4)/n^(3/2) under RH.
  The paper does not compute maxima for fixed integer slope, and does not contain the far/near sieve analysis of PROOFS.md.

## Used in the proofs (PROOFS.md)
* H. L. Montgomery, R. C. Vaughan, "The large sieve", Mathematika 20 (1973), 119-134. Theorem 2 (p. 121): pi(x+y; k, l) - pi(x; k, l) < 2y/(phi(k) log(y/k)) for y > k; k = l = 1: pi(x+y) - pi(x) < 2y/log y for y > 1 (also (1.12), Corollary 2: pi(M+N) - pi(M) <= 2 pi(N)). Used in T1(a).
* H. L. Montgomery, R. C. Vaughan, Multiplicative Number Theory II: Primes and Sieves. Theorem 19.13 (p. 165, Montgomery 1968, arithmetic large sieve): used in T1(b) (independent proof of a span bound). Section 18.5 (p. 131 ff.) prime k-tuples.
  The book only cites the Brun-Titchmarsh inequality (Theorem 3.9 of Vol. I).
* H. L. Montgomery, R. C. Vaughan, Multiplicative Number Theory I (2007). p. 223: "by the Brun-Titchmarsh inequality (Theorem 3.9) ... pi(x+y) - pi(x) < (2+eps) pi(y) for y > y_0(eps)".
* J. B. Rosser, L. Schoenfeld, "Approximate formulas for some functions of prime numbers", Illinois J. Math. 6 (1962), 64-94. Theorem 2, (3.4), p. 69: pi(x) < x/(log x - 3/2) for x > e^(3/2) (hence x >= 4.48169); it follows (Section 7 of the paper) from (3.2), pi(x) < (x/log x)(1 + 3/(2 log x)) for x > 1, by the inequality (x/log x)(1 + a/log x) < x/(log x - a) for e^a < x with a = 3/2. Used for the convex-hull section (FINDINGS.md, Section 3).
* G. H. Hardy, J. E. Littlewood, "Some problems of 'Partitio Numerorum'; III", Acta Math. 44 (1923), 1-70 (Section 5). Section 5.3: Conjecture B (prime pairs p, p+k, with the factor product over odd primes p | k of (p-1)/(p-2)); Section 5.61: Theorem G (upper bound for the maximal number of primes in an interval) and the function Q(x); Section 5.62-5.69: Theorem X1, formulas (5.663)-(5.667): number of n <= x with n+b_1..n+b_m all prime ~ G(b) Li_m(x), G = C_m * H(b) (singular series), as a consequence
  of their Hypothesis X; Theorem X2: a tuple with a missing residue class modulo every prime p <= m is a possible group; Conjecture B (prime pairs). This is the quantitative k-tuples conjecture needed in T5.
* D. Hensley, I. Richards, "Primes in intervals", Acta Arith. 25 (1974), 375-391. Conjecture (B) = prime k-tuples (qualitative: infinitely many n); rho*(x) = maximum size of an admissible tuple in an interval of length x;
  main theorem rho*(x) - pi(x) -> infinity, >= (log 2 - eps) x/(log x)^2; hence (A) pi(x+y) <= pi(x)+pi(y) and (B) are incompatible. Cited by Montgomery-Vaughan 1973 (p. 121) and Pomerance 1979.

## Used in the heuristics (FINDINGS.md, Section 5)
* D. A. Goldston, H. L. Montgomery, "On pair correlations of zeros and primes in short intervals", in Analytic Number Theory and Diophantine Problems (Stillwater, OK, 1984), Progress in Math. 70, Birkhauser, Boston 1987, 183-203. Under RH, the pair correlation conjecture for the zeta zeros is equivalent to the integral of (psi(x+h) - psi(x) - h)^2 over [1, X] being ~ h X log(X/h) for X^eps <= h <= X^(1-eps); I know the statement from H. L. Montgomery, K. Soundararajan, "Beyond pair correlation", arXiv:math/0003234, where it is quoted.
* P. X. Gallagher (see below): Poisson behaviour of primes in intervals of length lambda*log x under a uniform prime k-tuples hypothesis.

## Convex hull
* N. McNew, "The convex hull of the prime number graph", in Irregularities in the Distribution of Prime Numbers, Springer 2018, 125-141. Lemma 2.1: the hull edge after the vertex (m, p_m) has slope log m + log log m + o(1).
  Theorem 2.2: number of convex primes up to x is O(x^(2/3)/log^(2/3) x); lower bounds Corollary 2.5/2.6; Section 5: table of the number of convex primes up to 10^13; edge convex primes 5, 13, 23, 31, 43.
  **Our independent computation (src/crosschecks/convex_hull.c, data/convex_hull_check.txt) reproduces the counts 3, 6, 12, 22, 36, 65, 121, 223, 413 for x = 10^1 .. 10^9 exactly.** McNew does not discuss the support function max_k(n*k - p_k) or its relation to lines of integer slope.

## Consecutive primes in arithmetic progression (used only in RELATED_PROBLEMS.md)
* H. Dubner, T. Forbes, N. Lygeros, M. Mizony, H. Nelson, P. Zimmermann, "Ten consecutive primes in arithmetic progression", Math. Comp. 71 (2002), 1323-1328; Tables 2-3 list examples of 8, 9 and 10 consecutive primes in AP, all with common difference 210. First 6 consecutive primes in AP: 121174811, d = 30 (Lander-Parkin 1967); 7 primes d = 210 (Dubner-Nelson 1995); 8, 9, 10 found 1997-98.
  Eq. (2.2): the common difference of k consecutive primes in AP must contain all primes <= k: minimal d = 30 for k = 5, 6; 210 for k = 7..10; 2310 for k = 11, 12; 30030 for k = 13..16.
* L. J. Lander, T. R. Parkin, Math. Comp. 21 (1967), 489 (as cited in Dubner et al.).

## Related OEIS entries and further citations
* OEIS A232879 (John R. Phelan, Dec 2013; a(16)-a(21) by T. D. Noe): y-intercepts of the integer-slope lines tangent to the prime graph from below; equal to -c_hull(n) of docs/FINDINGS.md Section 3. Terms n = 1..21 compared with this repository's table: identical. Terms 22..27 are proved in docs/PROOF_A232879.md.
* Bounds used in docs/PROOF_A232879.md: J. B. Rosser, L. Schoenfeld, "Approximate formulas for some functions of prime numbers", Illinois J. Math. 6 (1962), 64-94, Theorem 2, inequality (3.4), p. 69: pi(x) < x/(log x - 3/2) for x > e^(3/2). P. Dusart, "Estimates of some functions over primes without R.H.", arXiv:1002.0442v1 (2010), Theorem 6.9, inequality (6.5): pi(x) <= (x/ln x)(1 + 1.2762/ln x) for x > 1 (also (6.6), (6.7)). L. Panaitopol, "Inequalities concerning the function pi(x): Applications", Acta Arith. 94 (2000), 373-381, Theorem 1, inequality (11): pi(x) < x/(log x - 1 - (log x)^(-1/2)) for x >= 6.
* OEIS A373813 (line cover; solver J. G. Mikkelsen https://github.com/jespergran98/prime-line-cover , Zenodo 10.5281/zenodo.20096556), A376187, A376188, A376190, A393445. The only independent recomputation here is the A376187 cross-check (src/crosschecks/crosscheck_A376187*.py).
* P. X. Gallagher, "On the distribution of primes in short intervals", Mathematika 23 (1976), 4-9 (Poisson distribution of primes in short intervals under a uniform prime k-tuples hypothesis).
