# a(n) and c(n) over ALL lines of slope n, n <= 27: an exhaustive computation

Date: 2026-12-21. Status: exact computation (no model, no heuristic); not a machine-checked proof.

## 1. What is computed

For an integer n >= 1 let P = floor(4 e^n) and, for every integer c, N(c) = #{k : p_k <= P, n*k - p_k = c} (the number of prime points (k, p_k), p_k <= 4 e^n, on the line p = n*k - c of slope n).
Then a(n) = max_c N(c) over **all** integers c, and c(n) is the smallest c with N(c) = a(n). Earlier versions of this repository obtained a(25), a(26), a(27) only for the c-ranges that
were scanned (lines within 6.1, 3.1, 3.5 e^(n/2) of the support line); this document closes that gap for n <= 27 by a computation over all c.

## 2. Method (coarse-to-fine counting; the same idea as a two-pass heavy-hitter count)

Let T be a threshold (taken equal to the claimed a(n)). Put cmin = (a lower bound for all values n*k - p_k, p_k <= P) and cmax = c_hull(n) = max_k (n*k - p_k) (so N(c) = 0 for c > cmax).
For a bucket B of consecutive integers, load(B) = sum over c in B of N(c) >= N(c) for every c in B.

* Stage 0: one pass over all primes p <= P (primes from primesieve's iterator; the index k comes from chunk prime counts `count_primes`, and the final k of every chunk is checked against the next chunk's start).
  Count the load of every bucket of width 256 of [cmin, cmax]. Keep the buckets with load >= T.
* Stage 1: a second pass; for the kept buckets count the loads of their 16 sub-buckets of width 16. Keep those with load >= T.
* Stage 2: a third pass; for the kept sub-buckets count N(c) exactly for each single c.

**Correctness.** If N(c) >= T then the width-256 bucket containing c has load >= N(c) >= T, hence is kept; inside it the width-16 sub-bucket containing c has load >= T, hence is kept; so c gets its exact count in stage 2.
Therefore the list printed by the program contains **every** integer c with N(c) >= T, each with its exact N(c). With T = a(n) (the claimed value) the output is the set of all lines with at least a(n) points:
if it contains exactly the claimed line(s) with count a(n), then a(n) is the true maximum over all c and c(n) is the smallest c in the list.
The program aborts if any n*k - p_k falls outside [cmin, cmax] or if a chunk's prime count disagrees with `count_primes`; neither happened.

## 3. Results

| n | P = floor(4 e^n) | pi(P) | a(n) | c(n) | levels with N(c) >= a(n) over all c |
|---|---|---|---|---|---|
| 25 | 288019597349 | 11364750647 | **1010** | **3143446011** | 1 |
| 26 | 782918437715 | 29717917969 | **3368** | **8186308831** | 1 |
| 27 | 2128192962407 | 77822810057 | **2739** | **21356506643** | 1 |

So for n = 25, 26, 27 no other line of slope n (any integer intercept) contains a(n) or more of the prime points with p_k <= 4 e^n. These are the values found earlier in the scanned ranges (PROFILE.md Sections 4-6), now confirmed over all c.
(floor(4 e^n) was checked with 50-digit arithmetic: the fractional parts of 4 e^n for n = 16..27 are 0.08, 0.01, 0.55, 0.85, 0.64, 0.93, 0.53, 0.996, 0.37, 0.54, 0.36, 0.19, so the floor is not at risk.)

**Validation on the known rows.** The same program, run with T = a(n) and cmax = c_hull(n) for each n = 1..24 of the table in C_SEQUENCE.md Section 0 (computed earlier by a different program, data/results.csv),
returns exactly the tabulated a(n) and c(n) for all 24 values of n, including the ties (n = 6: c = 71, 73; n = 16: c = 638591, 638623, 638629): data/exhaustive_levels/out_n1_24_summary.txt.

Sizes of the stages (n = 27): 49 063 080 255 levels, 191 652 658 width-256 buckets (1 852 242 with load >= 2739); the stage-1 and stage-2 work lists are small (e.g. n = 27: 120 117 sub-buckets with load >= 2739 in stage 1, 1 921 872 levels counted exactly in stage 2).
Time on 2 cores (wall clock): n = 25 about 2 min, n = 26 about 6 min, n = 27 about 17 min after the prime counting at the start (which took about 5 min for n = 27); memory under 1 GB.

## 4. What is and is not established

Established (as a computation): a(25) = 1010, a(26) = 3368, a(27) = 2739 and c(25) = 3143446011, c(26) = 8186308831, c(27) = 21356506643 for the definition of Section 1, and the full table n <= 24 reproduced by an independent program.
Trusted: the prime enumeration of primesieve 13.1 (also used in the cross-check of INDEPENDENT_CHECK.md, where it agreed with two other implementations and with Lucy's pi), the compiler and the hardware.
Not claimed: any statement about n > 27, any asymptotic statement, any claim about the model of PROFILE.md (which remains an expectation, not a theorem). Also not a formal proof: no proof assistant was used.

## 5. Reproduce

```
# primesieve 13.1 built with cmake as in docs/PROOF_A232879.md Section 6
g++ -O3 -march=native -fopenmp -std=c++17 -Iprimesieve/include -o exh_levels src/search/exh_levels.cpp build/libprimesieve.a -lpthread
./exh_levels 25 3143634039 1010        # n, c_hull(n), T = claimed a(n)   (about 2 min on 2 cores)
./exh_levels 26 8186375345 3368        # about 6 min
./exh_levels 27 21356572033 2739       # about 25 min including the prime counting
```
Outputs: data/exhaustive_levels/out25.txt, out26.txt, out27.txt; checksums (SHA-256): exh_levels.cpp 894c138e48cff3750157f46854ed315620df59f195a05cc631c60e8e6afadaac; out25.txt c70b40664a7d167a31d9f41521fd829db367443c9f029df159f0254bd8c2f16b; out26.txt 050864e5ea651afaaa7c22791d8d6809ae7f3af85c16c03ef9a443271d359437; out27.txt bef6437479ddad4ea4e6b264c84d7cc3a754d5d460d0742753d13ec8701cb3a9; out_n1_24_summary.txt e3cf515330fed4105b6755bcab90fb52bfbd770618f94e208f02577173f7fa8b.

## 6. Where the idea comes from

The covering/counting arguments of Kominers-Mrazovic-Pomerance-Sole (arXiv:2605.22752), Theorem 6, bound the number of prime points on a line by confining it to a thin band around li(x) (a line meets such a band in at most two intervals because li is concave).
That bound is of the right kind for asymptotics but, as far as I can judge by an order-of-magnitude estimate (not computed here), it allows millions of primes per line at the depth of the best line while a(n) is a few thousand, so it cannot decide a(n) for a given n; the exact answer needs a computation. The computation uses
only the elementary fact load(bucket) >= N(c), not any estimate for pi(x) - li(x).
