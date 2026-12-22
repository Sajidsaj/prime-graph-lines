// check_hull.c - independent recomputation of c_hull(n) = max over primes p of (n*pi(p) - p), n = 20..27 (A232879(n) = -c_hull(n)).
// Written separately from src/search/profile_dump.c (different data structure: bit-packed odd-only segments, per-segment start offsets, no persistent state).
//   usage: ./check_hull LO HI K0     sieve the primes in [LO, HI); LO and HI must be multiples of 2^24; K0 = pi(LO - 1) (0 if LO = 0)
// prints   ANCHOR x k     (k = pi(x - 1) at every multiple of 2^37, for comparison with an independent pi(x), e.g. Lucy's algorithm)
//          BEST n value p k   for each n, and  END HI kfinal  (kfinal = pi(HI - 1)).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef long long ll; typedef unsigned long long ull;
#define NN 8
static const int NS[NN] = {20, 21, 22, 23, 24, 25, 26, 27};
#define SEGBITS (1 << 23)
#define SEGNUM (2LL * SEGBITS)
#define WORDS (SEGBITS / 64)
static ll best[NN], bp[NN], bk[NN];
static inline void ev(ll p, ll k) {
  for (int i = 0; i < NN; i++) { ll v = (ll)NS[i] * k - p; if (v > best[i]) { best[i] = v; bp[i] = p; bk[i] = k; } }
}
int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s LO HI K0\n", argv[0]); return 1; }
  ll LO = atoll(argv[1]), HI = atoll(argv[2]), K0 = atoll(argv[3]);
  if (LO % SEGNUM || HI % SEGNUM) { fprintf(stderr, "LO and HI must be multiples of %lld\n", SEGNUM); return 1; }
  for (int i = 0; i < NN; i++) best[i] = -(1LL << 62);
  ll sq = (ll)sqrt((double)HI) + 2; char *c = calloc(sq + 1, 1);
  for (ll i = 2; i * i <= sq; i++) if (!c[i]) for (ll j = i * i; j <= sq; j += i) c[j] = 1;
  ll nq = 0; ll *Q = malloc(sizeof(ll) * (sq / 2 + 16)); for (ll i = 3; i <= sq; i += 2) if (!c[i]) Q[nq++] = i;
  free(c);
  ull *seg = malloc(WORDS * sizeof(ull)); ll k = K0;
  if (LO == 0) { k = 1; ev(2, 1); }
  for (ll base = LO; base < HI; base += SEGNUM) {
    if ((base & ((1LL << 37) - 1)) == 0) { printf("ANCHOR %lld %lld\n", base, k); fflush(stdout); }
    memset(seg, 0xff, WORDS * sizeof(ull));
    if (base == 0) seg[0] &= ~1ULL;                       // the number 1
    ll top = base + SEGNUM;
    for (ll j = 0; j < nq; j++) {
      ll q = Q[j]; if (q * q >= top) break;
      ll m;
      if (q * q >= base) m = q * q; else { m = ((base + q - 1) / q) * q; if ((m & 1) == 0) m += q; }
      for (ll idx = (m - base - 1) / 2; idx < SEGBITS; idx += q) seg[idx >> 6] &= ~(1ULL << (idx & 63));
    }
    for (ll w = 0; w < WORDS; w++) {
      ull x = seg[w];
      while (x) { int b = __builtin_ctzll(x); x &= x - 1; ll p = base + 2 * (w * 64 + b) + 1; k++; ev(p, k); }
    }
  }
  for (int i = 0; i < NN; i++) printf("BEST %d %lld p=%lld k=%lld\n", NS[i], best[i], bp[i], bk[i]);
  printf("END %lld %lld\n", HI, k);
  return 0;
}
