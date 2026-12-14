// Variance of the number of primes in short intervals near x = e^n, compared with the Poisson/Cramer value h/log x.
// For a window start t in [lo*e^n, hi*e^n] (step h/4) and length h the residual is  r = pi(t+h) - pi(t) - (li(t+h) - li(t)).
// Reported: Var(r) / (h / log x)   (1 for independent "primes"; Goldston-Montgomery: about 1 - log h / log x for x^eps <= h <= x^(1-eps) under RH + pair correlation).
// usage: ./short_interval_variance N_MAX [lo hi]      (N_MAX = largest n; sieves all primes up to hi*e^N_MAX; about 20 s per 1e9 and 1/16 byte per integer)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef long long ll; typedef uint64_t u64;
static u64 *bits; static uint32_t *pref; static ll X;   // bit i <-> odd number 2i+1 is prime
static inline int odd_prime(ll i){return (bits[i>>6]>>(i&63))&1;}
static ll pi_of(ll x){ // number of primes <= x (x >= 2)
  if(x<2) return 0; ll i=(x-1)/2; // odd numbers 1,3,..,2i+1 <= x ; bit 0 (the number 1) is cleared
  ll w=i>>6; ll cnt=pref[w]; u64 m = ((i&63)==63)? ~0ULL : ((1ULL<<((i&63)+1))-1);
  cnt += __builtin_popcountll(bits[w]&m); return cnt+1;}  // +1 for the prime 2
static double invlog(double t){return 1.0/log(t);}
static double li_diff(double a,double b){ // integral of dt/log t on [a,b], Simpson with 16 panels
  int M=16; double h=(b-a)/M,s=invlog(a)+invlog(b); for(int i=1;i<M;i++) s+=invlog(a+i*h)*((i&1)?4:2); return s*h/3;}
int main(int argc,char**argv){
  int NM=atoi(argv[1]); double lo=argc>2?atof(argv[2]):0.6, hi=argc>3?atof(argv[3]):1.4;
  X=(ll)(hi*exp((double)NM))+1000; ll nb=X/2+64; ll nw=nb/64+2;
  bits=malloc(nw*8); memset(bits,0xFF,nw*8); bits[0]&=~1ULL; // 1 is not prime
  for(ll p=3;p*p<=X;p+=2) if(odd_prime((p-1)/2)) for(ll m=p*p;m<=X;m+=2*p) bits[(m-1)/2>>6]&=~(1ULL<<(((m-1)/2)&63));
  pref=malloc((nw+1)*4); uint32_t c=0; for(ll w=0;w<nw;w++){pref[w]=c; c+=__builtin_popcountll(bits[w]);}
  printf("# primes <= %lld sieved; windows start in [%.2f, %.2f]*e^n, step h/4\n",X,lo,hi);
  printf("# n  h  h/(n e^(2n/3))  windows  Var(r)/(h/log x)  1-log h/log e^n\n");
  for(int n=16;n<=NM;n++){
    double en=exp((double)n); double t0=lo*en,t1=hi*en;
    double hn=n*exp(2.0*n/3.0);
    double hs[]={1e3,1e4,1e5,3e5,1e6,3e6,1e7,3e7,1e8};
    for(int j=-1;j<9;j++){
      double h = (j<0)? hn : hs[j]; if(h>(t1-t0)/6) continue;
      ll step=(ll)(h/4); if(step<1)step=1; double sum=0,sum2=0; ll N=0;
      for(double t=t0;t+h<=t1;t+=step){ ll a=(ll)t,b=(ll)(t+h); double r=(double)(pi_of(b)-pi_of(a))-li_diff((double)a,(double)b); sum+=r;sum2+=r*r;N++; }
      double mean=sum/N, var=sum2/N-mean*mean;   // variance about the sample mean
      printf("%d %.0f %.2f %lld %.3f %.3f%s\n",n,h,h/hn,N,var/(h/log(en)),1.0-log(h)/(double)n, j<0?"   <- h = n*e^(2n/3)":"");
    }
  }
  return 0;}
