// best_line.cpp - for the line p = n*k - c: number of points with p <= floor(4 e^n) found in [lo*e^n, hi*e^n], first and last point.
// usage: ./best_line n c lo hi      (lo, hi as multiples of e^n, e.g. 0.1 4.0 - hi=4 means up to 4e^n; the count is capped at P=floor(4 e^n))
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <omp.h>
typedef long long ll;
int main(int argc, char** argv) {
  int n = atoi(argv[1]); ll c = atoll(argv[2]); long double lo = strtold(argv[3], 0), hi = strtold(argv[4], 0);
  ll P = (ll)floorl(4.0L * expl((long double)n)); ll A = (ll)(lo * expl((long double)n)); ll B = (ll)(hi * expl((long double)n)); if (B > P) B = P; if (A < 2) A = 2;
  ll C = 1LL << 33; int nch = (int)((B - A + 1 + C - 1) / C);
  std::vector<ll> cs(nch), ce(nch), k0(nch + 1, 0);
  k0[0] = (ll)primesieve::count_primes(0, A - 1);
  for (int j = 0; j < nch; j++) { cs[j] = A + (ll)j * C; ce[j] = std::min(B + 1, cs[j] + C); k0[j + 1] = k0[j] + (ll)primesieve::count_primes(cs[j], ce[j] - 1); }
  std::vector<ll> cnt(nch, 0), fk(nch, -1), fp(nch, 0), lk(nch, -1), lp(nch, 0);
  #pragma omp parallel for schedule(dynamic, 1) num_threads(2)
  for (int j = 0; j < nch; j++) {
    primesieve::iterator it(cs[j]); ll k = k0[j];
    for (;;) { ll p = (ll)it.next_prime(); if (p >= ce[j]) break; k++;
      if ((ll)n * k - p == c) { cnt[j]++; if (fk[j] < 0) { fk[j] = k; fp[j] = p; } lk[j] = k; lp[j] = p; } }
    if (k != k0[j + 1]) fprintf(stderr, "CHUNK MISMATCH %d\n", j);
  }
  ll tot = 0, FK = -1, FP = 0, LK = -1, LP = 0;
  for (int j = 0; j < nch; j++) { tot += cnt[j]; if (fk[j] >= 0) { if (FK < 0) { FK = fk[j]; FP = fp[j]; } LK = lk[j]; LP = lp[j]; } }
  printf("n=%d c=%lld window=[%lld,%lld] points=%lld first_k=%lld first_prime=%lld last_k=%lld last_prime=%lld  (P=%lld; first/last in e^n units: %.4Lf %.4Lf)\n", n, c, A, B, tot, FK, FP, LK, LP, P, (long double)FP / expl((long double)n), (long double)LP / expl((long double)n));
  return 0;
}
