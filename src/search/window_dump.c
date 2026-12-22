// window_dump - dump (p, k = pi(p)) for every STRIDE-th prime k in the window [lo, hi] (given as multiples of e^n); binary int64 pairs on stdout.
//   usage: ./window_dump n flo fhi stride > out.bin        e.g. ./window_dump 24 0.955 1.045 101 > w24.bin
// Used by src/structure/gauss_test.py (docs/PROFILE.md, Section 1) to measure the remainder r(p) = n*pi(p) - p - g_n(p) at n = 20 .. 26.
// The index k is the true prime index (the sieve counts all primes from 2 on); uses a segmented odd-only sieve (about 1e9 numbers per second).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
#define S (1<<20)
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: %s n flo fhi stride\n",argv[0]);return 1;}
  int n=atoi(argv[1]); double flo=atof(argv[2]),fhi=atof(argv[3]); ll stride=atoll(argv[4]);
  double x0=exp((double)n); ll lo=(ll)(flo*x0), hi=(ll)(fhi*x0);
  ll sq=(ll)sqrt((double)hi)+2; char*bs=malloc(sq+1); memset(bs,1,sq+1); bs[0]=bs[1]=0;
  for(ll i=2;i*i<=sq;i++)if(bs[i])for(ll j=i*i;j<=sq;j+=i)bs[j]=0;
  int nb=0; ll*bp=malloc(sizeof(ll)*(sq/2+10)); for(ll i=3;i<=sq;i+=2)if(bs[i])bp[nb++]=i;
  ll*nx=malloc(sizeof(ll)*nb); for(int j=0;j<nb;j++){ll q=bp[j]; nx[j]=(q*q-1)/2;}
  unsigned char*f=malloc(S); ll k=1; ll nseg=hi/(2LL*S)+1; ll cnt=0;
  for(ll sg=0;sg<nseg;sg++){
    ll low=sg*2LL*S, high=low+2LL*S; memset(f,1,S); if(sg==0)f[0]=0;
    ll bsg=sg*(ll)S;
    for(int j=0;j<nb;j++){ll q=bp[j]; if(q*q>=high)break; ll x=nx[j]; for(;x<bsg+S;x+=q)f[x-bsg]=0; nx[j]=x;}
    if(high<lo){ ll c=0; for(int i=0;i<S;i++)c+=f[i]; k+=c; continue; }
    for(int i=0;i<S;i++) if(f[i]){ ll p=low+2LL*i+1; k++; if(p>hi||p<lo)continue; if(k%stride==0){ ll rec[2]={p,k}; fwrite(rec,sizeof(ll),2,stdout); cnt++; } }
  }
  fprintf(stderr,"n=%d: %lld records, last k=%lld\n",n,cnt,k); return 0; }
