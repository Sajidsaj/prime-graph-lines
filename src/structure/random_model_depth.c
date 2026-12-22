// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Sajid Khan Hussain
// random_model_depth.c = random_model.c plus one more output column: the DEPTH of the best level below the maximum of the walk,
//   depth = max_k W(k) - (smallest level visited most often), the model analogue of delta(n) = c_hull(n) - c(n); and a 7th column: the number of levels
//   that attain the maximum (ties; the real sequence has ties at n = 6 and 16).
// usage: ./random_model_depth n mode reps seed [Hf]     output per replicate: n mode rep best clipped depth ties
//        (use mode 1; compare depth/exp(n/2) with delta(n)/exp(n/2) of the real primes, see docs/C_SEQUENCE.md)
// Random (Cramer-type) model for the maximum local time of the walk W(k)=n*k-m_k.
// mode 1: every integer m coprime to n is selected independently with prob (n/phi(n))/ln m
// mode 0: every integer m>=2 is selected independently with prob 1/ln m   (no arithmetic)
// Window: m in [e^n - H, e^n + H], H = min(Hf*n*e^(2n/3), 0.8*e^n).  Output per replicate: max visits to one level.
// usage: ./random_model n mode reps seed [Hf]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef long long ll;
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=rotl(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static uint64_t sm(uint64_t*x){uint64_t z=(*x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static ll gcdl(ll a,ll b){while(b){ll t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  int n=atoi(argv[1]); int mode=atoi(argv[2]); int reps=atoi(argv[3]); uint64_t seed=strtoull(argv[4],0,10);
  double Hf=argc>5?atof(argv[5]):5.0;
  int phi=0; char*unit=malloc(n); for(int r=0;r<n;r++){unit[r]=(gcdl(r,n)==1)||(n==1); phi+=unit[r];}
  double Cq = mode? (double)n/phi : 1.0;
  double en=exp((double)n); double H=Hf*n*exp(2.0*n/3.0); if(H>0.8*en)H=0.8*en;
  ll m0=(ll)(en-H), m1=(ll)(en+H);
  const ll HS=1LL<<24; uint32_t*hist=calloc(HS,4); ll off=HS/2;
  for(int rep=0;rep<reps;rep++){
    uint64_t x=seed*1000003ULL+rep; for(int i=0;i<4;i++)s[i]=sm(&x);
    for(ll i=0;i<HS;i++)hist[i]=0;
    ll k=0; double q=0; uint32_t best=0; ll clip=0; ll maxW=-(1LL<<60); ll bestlev=0;
    for(ll m=m0;m<=m1;m++){
      if(((m-m0)&4095)==0) q=Cq/log((double)m);
      if(mode && !unit[m%n]) continue;
      if((double)(nxt()>>11)*(1.0/9007199254740992.0)<q){ k++; ll W=(ll)n*k-(m-m0)+off; if(W<0||W>=HS){clip++;continue;} uint32_t v=++hist[W]; if(W>maxW)maxW=W; if(v>best){best=v;bestlev=W;} else if(v==best && W<bestlev){bestlev=W;} }
    }
    { ll lev=bestlev, ties=0; for(ll i=0;i<HS;i++){ if(hist[i]==best){ if(!ties)lev=i; ties++; } } printf("%d %d %d %u %lld %lld %lld\n",n,mode,rep,best,clip,(long long)(maxW-lev),ties); }
  }
  return 0;}
