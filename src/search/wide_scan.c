// Wide-window ALL-c scan: counts every intercept c (uint8 counters + hash overflow) for primes in [flo*e^n, fhi*e^n]; used earlier for the lower bounds a(25), a(26) (now exact, see exh_levels.cpp).
//   usage: ./wide_scan n flo fhi      e.g. ./wide_scan 25 0.4 2.5   (maximum 1010 at c = 3143446011)   ./wide_scan 26 0.5 2.0 (maximum 3368 at c = 8186308831)
// The counters cover a range of c that is computed from the prime number theorem plus the claimed intercept (table C0), so this is a scan of the primes in the window, not a proof of absence outside it.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long ll;
static const ll C0[27]={0,-1,1,4,11,28,71,179,429,1061,2603,6497,15967,39825,98899,253574,638591,1621247,4132129,10566544,27128411,69801853,180191043,466343633,1209439339,3143446011LL,8186308831LL};
#define S (1<<20)
#define HB 22
static ll hk[1<<HB]; static int hv[1<<HB];
static void hinc(ll key){ ll h=(key*0x9E3779B97F4A7C15ULL)>>(64-HB); h&=(1<<HB)-1; while(hk[h]!=-1&&hk[h]!=key)h=(h+1)&((1<<HB)-1); if(hk[h]==-1){hk[h]=key;hv[h]=256;} else hv[h]++; }
static double pe(double X){double L=log(X);return X/L*(1+1/L+2/(L*L));}
int main(int argc,char**argv){
  int n=atoi(argv[1]); double flo=atof(argv[2]),fhi=atof(argv[3]);
  double x0=exp((double)n); ll lo=(ll)(flo*x0), hi=(ll)(fhi*x0);
  ll c_lo=(ll)(n*pe((double)lo)-lo), c_hi=(ll)(n*pe((double)hi)-hi);
  ll cmin=(c_lo<c_hi?c_lo:c_hi)-300000000LL, cmax=C0[n]+300000000LL; ll csize=cmax-cmin+1;
  printf("n=%d window [%lld,%lld] c range [%lld,%lld] size=%lld bytes\n",n,lo,hi,cmin,cmax,csize); fflush(stdout);
  unsigned char*cnt=calloc(csize,1); if(!cnt){printf("alloc failed\n");return 1;}
  memset(hk,-1,sizeof(hk));
  ll sq=(ll)sqrt((double)hi)+2; char*bs=malloc(sq+1); memset(bs,1,sq+1); bs[0]=bs[1]=0;
  for(ll i=2;i*i<=sq;i++)if(bs[i])for(ll j=i*i;j<=sq;j+=i)bs[j]=0;
  int nb=0; ll*bp=malloc(sizeof(ll)*(sq/2+10)); for(ll i=3;i<=sq;i+=2)if(bs[i])bp[nb++]=i;
  ll*nx=malloc(sizeof(ll)*nb); for(int j=0;j<nb;j++){ll q=bp[j]; nx[j]=(q*q-1)/2;}
  unsigned char*f=malloc(S); ll k=1, oob=0; ll nseg=hi/(2LL*S)+1;
  for(ll sg=0;sg<nseg;sg++){
    ll low=sg*2LL*S, high=low+2LL*S; memset(f,1,S); if(sg==0)f[0]=0;
    ll bsg=sg*(ll)S;
    for(int j=0;j<nb;j++){ll q=bp[j]; if(q*q>=high)break; ll x=nx[j]; for(;x<bsg+S;x+=q)f[x-bsg]=0; nx[j]=x;}
    if(high<lo){ ll c=0; for(int i=0;i<S;i++)c+=f[i]; k+=c; continue; }
    for(int i=0;i<S;i++) if(f[i]){ ll p=low+2LL*i+1; k++; if(p<lo||p>hi)continue;
      ll o=(ll)n*k-p-cmin; if(o<0||o>=csize){oob++;continue;}
      if(cnt[o]<255)cnt[o]++; else hinc(o); }
  }
  int best=0; for(ll o=0;o<csize;o++) if(cnt[o]>best)best=cnt[o];
  for(ll h=0;h<(1<<HB);h++) if(hk[h]!=-1&&hv[h]>best)best=hv[h];
  printf("max count=%d  out-of-range=%lld\nattained at c = ",best,oob);
  for(ll o=0;o<csize;o++) if(best<=255&&cnt[o]==best)printf("%lld ",cmin+o);
  for(ll h=0;h<(1<<HB);h++) if(hk[h]!=-1&&hv[h]==best)printf("%lld ",cmin+hk[h]);
  int ns=0; for(ll h=0;h<(1<<HB);h++) if(hk[h]!=-1)ns++; printf("\nlines with >=256 points: %d\n",ns);
  return 0;}
