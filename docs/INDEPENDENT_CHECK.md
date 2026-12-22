# Independent recomputation of c_hull(n) = -A232879(n), n = 20..27   [Computed; second program, full range]

Date: 2026-12-21. Purpose: confirm A232879(22..27) with a program that shares no code with `src/search/profile_dump.c`.

## Program
`src/crosschecks/check_hull.c` (new code): bit-packed, odd-only segmented sieve (segment = 2^24 numbers), start offsets recomputed for every
segment (no state carried between segments except the prime counter k), and for every prime p it updates max(n*k - p) for n = 20..27 at once.
`gcc -O3 -march=native -o check_hull src/crosschecks/check_hull.c -lm`, run as `./check_hull LO HI K0` (LO, HI multiples of 2^24; K0 = pi(LO-1)).

## Range
Whole range 0 <= p < HI = 2394226163712 = 4.500017 * e^27 > e^28.5, in two halves run in parallel
(`./check_hull 0 1200007151616 0` and `./check_hull 1200007151616 2394226163712 44821908557`), about 30 minutes each on one core.
Rosser-Schoenfeld (pi(x) < x/(ln x - 3/2) for x > e^1.5) gives n*pi(x) - x < 0 for x > e^(n+1.5), so for n <= 27 nothing beyond e^28.5 can exceed a value already found.

## Check of the prime counter
For every multiple x of 2^37 the program prints k = pi(x-1). All 17 of these values (and the two end points) were compared with
pi(x-1) from Lucy_Hedgehog's algorithm (`src/crosschecks/lucy_mod.py`, a different method; `src/crosschecks/cmp_anchors.py`): 0 mismatches.
The first half ends at k = 44821908557 = Lucy pi(1200007151616 - 1); the second half ends at k = 87174912902 = Lucy pi(2394226163712 - 1).
So no prime in [0, HI) was skipped or counted twice (an error would have to be exactly compensated).

## Result (data/independent_check/out1.txt, out2.txt; maxima of the two halves combined)
| n | max (n*k - p) = c_hull(n) | p | k = pi(p) | A232879(n) | vs. earlier program / OEIS |
|---|---|---|---|---|---|
| 20 | 27130829 | 480267751 | 25369929 | -27130829 | equals OEIS a(20) |
| 21 | 69814219 | 1310918897 | 65749196 | -69814219 | equals OEIS a(21) |
| 22 | 180215047 | 3571885789 | 170550038 | -180215047 | same as profile_dump |
| 23 | 466362424 | 9744334511 | 443943345 | -466362424 | same |
| 24 | 1209473911 | 26554262369 | 1156822345 | -1209473911 | same |
| 25 | 3143634039 | 71475605611 | 2984769586 | -3143634039 | same |
| 26 | 8186375345 | 195791070353 | 7845286373 | -8186375345 | same |
| 27 | 21356572033 | 531775155419 | 20486360276 | -21356572033 | same |

In the second half all maxima sit at its first prime (the function is already decreasing there); for n = 27 that value is 10184379427 < 21356572033.
n*k - p was recomputed from (p, k) for every row: it equals the maximum.

## What this is and is not
- The two programs agree on every n from 20 to 27 over the whole range required by the Rosser-Schoenfeld bound; the prime counter agrees with Lucy's pi at 19 points.
- It is a computation, not a formal proof; the bound beyond e^(n+1.5) rests on the published Rosser-Schoenfeld inequality.
- sha256: check_hull.c 36e0332e..., out1.txt f12aa441..., out2.txt 1564a0cf...

## Third check: primesieve library (2026-12-21)
Library: primesieve 13.1 (github.com/kimwalisch/primesieve, commit 727994881ba6a058e2353d3117e312c03516c3e3), built with cmake
(`cmake ../primesieve -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON -DBUILD_TESTS=OFF -DBUILD_EXAMPLES=OFF && cmake --build . --parallel 2`).
Program `src/crosschecks/ps_recount.cpp`:
`g++ -O3 -march=native -fopenmp -std=c++17 -Iprimesieve/include -o ps_recount src/crosschecks/ps_recount.cpp build/libprimesieve.a -lpthread; ./ps_recount 2394226163712 37`
It counts the primes of every chunk [j*2^37, (j+1)*2^37) with primesieve::count_primes (popcount path), then re-scans each chunk prime by prime with primesieve::iterator
(generation path) and checks that the iterator's final k equals the prefix sum of the counts (18/18 chunks OK), tracking max(n*k - p) for n = 20..27.
Output: data/independent_check/primesieve_recount_output.txt (sha256 6376e388...).
Result: identical (value, p, k) for every n = 20..27 to the table above (check_hull) and to profile_dump; pi(chunk end - 1) at all 18 chunk boundaries equals Lucy's pi (0 mismatches);
total pi(2394226163712 - 1) = 87174912902, the same as check_hull and Lucy.
So three programs (profile_dump, check_hull, primesieve-based) and Lucy's pi agree. Still a computation; the tail bound beyond e^(n+1.5) rests on Rosser-Schoenfeld.

The full statement and proof for n = 1..27 (tail lemma, finite computation, trust base) is in docs/PROOF_A232879.md.
