// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Sajid Khan Hussain
// random_model_sieved_depth.c = random_model_sieved.c plus one more output column: depth = max_k W(k) - (smallest level visited most often),
//   the model analogue of delta(n) = c_hull(n) - c(n).
// usage: ./random_model_sieved_depth n z reps seed [Hf]     output per replicate: n z rep best clipped depth
// Sieved ("Granville-type") random model for the maximum local time of W(k) = n*k - m_k.
// Integers m in a window around e^n that are coprime to every prime q in S are candidates; S = {primes <= z} U {primes dividing n}.
// Each candidate is called "prime" independently with probability C/log m, C = prod_{q in S} (1 - 1/q)^(-1),
// so the density of "primes" is 1/log m as for the real primes, and the correlations between "primes" at distance d
// carry the Hardy-Littlewood factor for the primes in S (pair factor prod_{odd q | d} (q-1)/(q-2) for q in S).
// z = 1 gives S = primes dividing n (= mode 1 of random_model.c).
// usage: ./random_model_sieved n z reps seed [Hf]       output lines: n z rep best clipped
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef long long ll;
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=rotl(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static uint64_t sm(uint64_t*x){uint64_t z=(*x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
int isprime_small(int q){if(q<2)return 0;for(int d=2;d*d<=q;d++)if(q%d==0)return 0;return 1;}
int main(int argc,char**argv){
  int n=atoi(argv[1]); int z=atoi(argv[2]); int reps=atoi(argv[3]); uint64_t seed=strtoull(argv[4],0,10);
  double Hf=argc>5?atof(argv[5]):5.0;
  int S[64],ns=0; for(int q=2;q<=(z>n?z:n);q++){ if(!isprime_small(q))continue; if(q<=z || n%q==0) S[ns++]=q; }
  // groups of moduli <= 2e6
  int gmod[8],gn=0; int gq[8][16],gcnt[8]; ll cur=1; gcnt[0]=0; gmod[0]=1;
  for(int i=0;i<ns;i++){ if(cur*S[i]>2000000){gmod[gn]=(int)cur;gn++;gcnt[gn]=0;cur=1;} gq[gn][gcnt[gn]++]=S[i]; cur*=S[i]; }
  gmod[gn]=(int)cur; gn++;
  char*flag[8]; for(int g=0;g<gn;g++){ flag[g]=malloc(gmod[g]); for(int r=0;r<gmod[g];r++){ char ok=1; for(int j=0;j<gcnt[g];j++) if(r%gq[g][j]==0) ok=0; flag[g][r]=ok; } }
  double C=1.0; for(int i=0;i<ns;i++) C/= (1.0-1.0/S[i]);
  double en=exp((double)n); double H=Hf*n*exp(2.0*n/3.0); if(H>0.8*en)H=0.8*en;
  ll m0=(ll)(en-H), m1=(ll)(en+H);
  const ll HS=1LL<<24; uint32_t*hist=calloc(HS,4); ll off=HS/2;
  for(int rep=0;rep<reps;rep++){
    uint64_t x=seed*1000003ULL+rep; for(int i=0;i<4;i++)s[i]=sm(&x);
    for(ll i=0;i<HS;i++)hist[i]=0;
    ll r[8]; for(int g=0;g<gn;g++) r[g]=m0%gmod[g];
    ll k=0; double q=0; uint32_t best=0; ll clip=0; ll maxW=-(1LL<<60);
    for(ll m=m0;m<=m1;m++){
      if(((m-m0)&4095)==0) q=C/log((double)m);
      int ok=1; for(int g=0;g<gn;g++){ ok&=flag[g][r[g]]; if(++r[g]==gmod[g]) r[g]=0; }
      if(!ok) continue;
      if((double)(nxt()>>11)*(1.0/9007199254740992.0)<q){ k++; ll W=(ll)n*k-(m-m0)+off; if(W<0||W>=HS){clip++;continue;} uint32_t v=++hist[W]; if(W>maxW)maxW=W; if(v>best)best=v; }
    }
    { ll lev=0; for(ll i=0;i<HS;i++){ if(hist[i]==best){lev=i;break;} } printf("%d %d %d %u %lld %lld\n",n,z,rep,best,clip,(long long)(maxW-lev)); fflush(stdout);}
  }
  return 0;}
