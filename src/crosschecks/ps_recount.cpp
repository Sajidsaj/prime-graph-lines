// ps_recount.cpp - third, independent recount of c_hull(n) = max_p (n*pi(p) - p), n = 20..27, using the primesieve library (built with cmake).
//   usage: ./ps_recount HI [CHUNK_LOG2]   scans all primes p < HI in chunks [j*2^L, (j+1)*2^L) (default L = 37).
//   Step 1: chunk prime counts with primesieve::count_primes (popcount path) -> prefix sums k0 (= pi(chunk start - 1)).
//   Step 2: every chunk is scanned prime by prime with primesieve::iterator (generation path), k = k0 + index, tracking max n*k - p.
//   Step 3: after each chunk, the iterator's final k is compared with the next chunk's k0.
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <omp.h>
using ll = long long;
static const int NS[8] = {20,21,22,23,24,25,26,27};
int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s HI [L]\n", argv[0]); return 1; }
  uint64_t HI = strtoull(argv[1], 0, 10); int L = argc > 2 ? atoi(argv[2]) : 37;
  uint64_t C = 1ULL << L; int nch = (int)((HI + C - 1) / C);
  std::vector<ll> k0(nch + 1, 0), cnt(nch, 0);
  for (int j = 0; j < nch; j++) {
    uint64_t a = (uint64_t)j * C, b = std::min(HI, a + C);       // chunk = [a, b)
    cnt[j] = (ll)primesieve::count_primes(a, b - 1);
    k0[j + 1] = k0[j] + cnt[j];
    printf("COUNT chunk %d [%llu, %llu) primes %lld  pi(%llu)=%lld\n", j, (unsigned long long)a, (unsigned long long)b, cnt[j], (unsigned long long)(b - 1), k0[j + 1]);
    fflush(stdout);
  }
  std::vector<ll> best(nch * 8, -(1LL << 62)), bp(nch * 8, 0), bk(nch * 8, 0), kend(nch, 0);
  #pragma omp parallel for schedule(dynamic, 1) num_threads(2)
  for (int j = 0; j < nch; j++) {
    uint64_t a = (uint64_t)j * C, b = std::min(HI, a + C);
    primesieve::iterator it(a);
    ll k = k0[j]; ll* B = &best[j * 8]; ll* P = &bp[j * 8]; ll* K = &bk[j * 8];
    for (;;) {
      uint64_t p = it.next_prime(); if (p >= b) break;
      k++;
      for (int i = 0; i < 8; i++) { ll v = (ll)NS[i] * k - (ll)p; if (v > B[i]) { B[i] = v; P[i] = (ll)p; K[i] = k; } }
    }
    kend[j] = k;
    #pragma omp critical
    { printf("SCAN chunk %d done k_end=%lld expected=%lld %s\n", j, k, k0[j + 1], k == k0[j + 1] ? "OK" : "MISMATCH"); fflush(stdout); }
  }
  for (int i = 0; i < 8; i++) {
    ll v = -(1LL << 62), p = 0, k = 0;
    for (int j = 0; j < nch; j++) if (best[j * 8 + i] > v) { v = best[j * 8 + i]; p = bp[j * 8 + i]; k = bk[j * 8 + i]; }
    printf("BEST %d %lld p=%lld k=%lld\n", NS[i], v, p, k);
  }
  printf("END %llu pi=%lld\n", (unsigned long long)HI, k0[nch]);
  return 0;
}
