// ps_small.cpp - max over primes p < HI of (n*pi(p) - p) for every n = 1..27 (primesieve iterator, single thread).
//   usage: ./ps_small HI      prints  "n value p k"  per n  and  "END HI pi"
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
typedef long long ll;
int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s HI\n", argv[0]); return 1; }
  uint64_t HI = strtoull(argv[1], 0, 10);
  ll best[28], bp[28], bk[28];
  for (int n = 1; n <= 27; n++) best[n] = -(1LL << 62);
  primesieve::iterator it; ll k = 0;
  for (;;) {
    uint64_t p = it.next_prime(); if (p >= HI) break; k++;
    for (int n = 1; n <= 27; n++) { ll v = (ll)n * k - (ll)p; if (v > best[n]) { best[n] = v; bp[n] = (ll)p; bk[n] = k; } }
  }
  for (int n = 1; n <= 27; n++) printf("%d %lld %lld %lld\n", n, best[n], bp[n], bk[n]);
  printf("END %llu %lld\n", (unsigned long long)HI, k);
  return 0;
}
