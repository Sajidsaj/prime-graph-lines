// exh_levels.cpp - EXHAUSTIVE mode of h(k) = n*k - p_k over ALL primes p_k <= P = floor(4*e^n), i.e. a(n) and c(n) over ALL integer c.
//   a(n) = max_c N(c),  N(c) = #{k : n*k - p_k = c, p_k <= P};  c(n) = smallest c with N(c) = a(n).
// Method (exact, no model): coarse-to-fine counting.  Any level c with N(c) >= T lies in a bucket (width 256, then 16, then 1) whose load is >= T.
//   stage 0: load of every width-256 bucket of [cmin,cmax];  keep buckets with load >= T.
//   stage 1: loads of the 16 sub-buckets (width 16) of the kept buckets; keep those with load >= T.
//   stage 2: exact N(c) for every c in the kept sub-buckets.  Every level with N(c) >= T is therefore listed with its exact count.
//   Primes come from primesieve (iterator); chunk starts k0 come from primesieve::count_primes and are cross-checked at the end of every chunk.
// usage: ./exh_levels n cmax T      (cmax = c_hull(n); T = threshold, e.g. the claimed a(n))
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <omp.h>
using namespace std; typedef long long ll; typedef unsigned long long ull;
static int n; static ll P, cmin, cmax, SZ; static ull T; static int nch;
static vector<ll> k0, cs, ce;
static vector<uint32_t> L0, L1, L2, R0, R1; static vector<uint64_t> B0, B1;
static vector<ull> list0, list1;
static int badflag = 0; static ll badc = 0;
static inline bool getbit(const vector<uint64_t>& B, ull i) { return (B[i >> 6] >> (i & 63)) & 1; }
static inline ull rnk(const vector<uint32_t>& R, const vector<uint64_t>& B, ull i) { return R[i >> 6] + __builtin_popcountll(B[i >> 6] & ((1ULL << (i & 63)) - 1)); }
template<int ST> static inline ll index_of(ll off) {
  if (ST == 0) return off >> 8;
  ull b0 = off >> 8; if (!getbit(B0, b0)) return -1;
  ull i1 = (rnk(R0, B0, b0) << 4) | ((off >> 4) & 15);
  if (ST == 1) return (ll)i1;
  if (!getbit(B1, i1)) return -1;
  return (ll)((rnk(R1, B1, i1) << 4) | (off & 15));
}
template<int ST> static void scan() {
  vector<uint32_t>& L = ST == 0 ? L0 : ST == 1 ? L1 : L2;
  #pragma omp parallel for schedule(dynamic, 1) num_threads(2)
  for (int j = 0; j < nch; j++) {
    primesieve::iterator it(cs[j]); ll k = k0[j]; ll cur = -1; uint32_t lc = 0;
    for (;;) {
      uint64_t p = it.next_prime(); if ((ll)p >= ce[j]) break; k++;
      ll c = (ll)n * k - (ll)p; ll off = c - cmin;
      if (off < 0 || off >= SZ) { badflag = 1; badc = c; continue; }
      ll idx = index_of<ST>(off); if (idx < 0) continue;
      if (idx == cur) lc++; else { if (cur >= 0) __atomic_fetch_add(&L[cur], lc, __ATOMIC_RELAXED); cur = idx; lc = 1; }
    }
    if (cur >= 0) __atomic_fetch_add(&L[cur], lc, __ATOMIC_RELAXED);
    if (k != k0[j + 1]) { fprintf(stderr, "CHUNK MISMATCH stage %d chunk %d: k=%lld expected %lld\n", ST, j, k, k0[j + 1]); badflag = 2; }
  }
  printf("stage %d scan done%s\n", ST, badflag ? "  *** PROBLEM flag set ***" : ""); fflush(stdout);
}
static void build(const vector<uint32_t>& L, vector<uint64_t>& B, vector<uint32_t>& R, vector<ull>& lst) {
  ull N = L.size(); B.assign((N + 63) / 64, 0); R.assign(B.size() + 1, 0); lst.clear();
  for (ull i = 0; i < N; i++) if (L[i] >= T) { B[i >> 6] |= 1ULL << (i & 63); lst.push_back(i); }
  for (size_t w = 0; w < B.size(); w++) R[w + 1] = R[w] + __builtin_popcountll(B[w]);
}
int main(int argc, char** argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s n cmax T\n", argv[0]); return 1; }
  n = atoi(argv[1]); cmax = atoll(argv[2]); T = strtoull(argv[3], 0, 10);
  P = (ll)floorl(4.0L * expl((long double)n));
  ll K = (ll)primesieve::count_primes(0, P); ll pmax; { primesieve::iterator it(P + 1); pmax = (ll)it.prev_prime(); }
  ll hend = (ll)n * K - pmax; ll margin = (ll)(1000.0 * exp(n / 2.0)) + 1000; cmin = hend - margin; SZ = cmax - cmin + 1;
  printf("n=%d P=floor(4e^n)=%lld pi(P)=%lld last prime=%lld h(end)=%lld cmin=%lld cmax=%lld levels=%lld T=%llu\n", n, P, K, pmax, hend, cmin, cmax, SZ, T);
  int L = 22; while (L < 35 && (1LL << L) * 48 < P) L++;
  ll C = 1LL << L; nch = (int)((P + 1 + C - 1) / C); k0.assign(nch + 1, 0); cs.resize(nch); ce.resize(nch);
  for (int j = 0; j < nch; j++) { cs[j] = (ll)j * C; ce[j] = min(P + 1, cs[j] + C); k0[j + 1] = k0[j] + (ll)primesieve::count_primes(cs[j], ce[j] - 1); }
  if (k0[nch] != K) { printf("COUNT MISMATCH %lld vs %lld\n", k0[nch], K); return 2; }
  printf("%d chunks of 2^%d, chunk counts sum to pi(P)\n", nch, L); fflush(stdout);
  ll S0 = (SZ >> 8) + 1; L0.assign(S0, 0); scan<0>();
  { ull ge = 0, ge2 = 0; ull tot = 0, mx = 0; for (auto v : L0) { tot += v; if (v > mx) mx = v; if (v >= T) ge++; if (v >= T / 2) ge2++; }
    printf("stage 0: buckets(256)=%lld total mass=%llu max load=%llu  load>=T: %llu   load>=T/2: %llu\n", S0, tot, mx, ge, ge2); }
  if (badflag) { printf("ABORT: level out of range (c=%lld) or chunk mismatch\n", badc); return 3; }
  build(L0, B0, R0, list0); { vector<uint32_t>().swap(L0); }
  L1.assign(list0.size() << 4, 0); scan<1>();
  { ull ge = 0; for (auto v : L1) if (v >= T) ge++; printf("stage 1: sub-buckets(16)=%zu  load>=T: %llu\n", L1.size(), ge); }
  build(L1, B1, R1, list1);
  L2.assign(list1.size() << 4, 0); scan<2>();
  ull best = 0; ll nbest = 0, argmin = 0; ll nge = 0;
  vector<pair<ll, ull>> found;
  for (ull i = 0; i < L2.size(); i++) if (L2[i] >= T) {
    ull i1 = list1[i >> 4]; ull b0 = list0[i1 >> 4]; ll c = cmin + (ll)(b0 << 8) + (ll)(((i1 & 15)) << 4) + (ll)(i & 15);
    found.push_back({c, L2[i]}); nge++;
  }
  sort(found.begin(), found.end());
  for (auto& f : found) if (f.second > best) best = f.second;
  for (auto& f : found) if (f.second == best) { if (nbest == 0) argmin = f.first; nbest++; }
  printf("stage 2: exact counts for %zu levels;  levels with N(c) >= T: %lld\n", L2.size(), nge);
  for (size_t i = 0; i < found.size() && i < 40; i++) printf("LEVEL %lld %llu\n", found[i].first, found[i].second);
  printf("RESULT n=%d  a(n)=%llu  c(n)=%lld  number of levels attaining it=%lld  (over ALL c, primes <= %lld)\n", n, best, argmin, nbest, P);
  if (badflag) printf("*** PROBLEM flag set: result not valid ***\n");
  return 0;
}
