// Exhaustive search for a(n) = max over ALL integers c of #{k : prime(k) = n*k - c, prime(k) <= LIMIT}.
//   usage:  ./exhaustive 1 LIMIT n      e.g.  ./exhaustive 1 $(python3 -c "import math;print(int(4*math.exp(16)))") 16     -> max=117 at c=638591 638623 638629
// How it works: a segmented sieve enumerates the primes in order; for each prime p = prime(k) the counter of the intercept c = n*k - p is increased.
// The counters cover every c that any prime <= LIMIT can produce (the range is computed from the prime number theorem with a large safety margin);
// the program counts the primes whose c fell outside the counter range and prints it as "out-of-range=0". If that number is 0, no line was missed.
// Memory: 2 bytes per counter, about 2*c(n)+1e8 counters (n = 20: 0.3 GB, n = 22: 0.8 GB, n = 24: about 5 GB).
//   mode 0 (first argument 0) is a faster windowed check used while developing: primes in [0.8, 1.2]*e^n, c within +-3000 of the claimed intercept table C0 below;
//   it only re-counts the claimed line and is NOT a search. Use mode 1 for results.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long ll; typedef unsigned long long ull;
static const ll C0[27]={0,-1,1,4,11,28,71,179,429,1061,2603,6497,15967,39825,98899,253574,638591,1621247,4132129,10566544,27128411,69801853,180191043,466343633,1209439339,3143446011LL,8186308831LL};
#define W 3000
#define S (1<<20)
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: %s 1 LIMIT n   (see header comment)\n",argv[0]);return 1;}
  int exh=atoi(argv[1]); ll XL=(ll)atof(argv[2]); int nn=argc-3; int ns[16]; for(int i=0;i<nn;i++)ns[i]=atoi(argv[i+3]);
  ll lo[16],hi[16],LIM=0;
  uint16_t *cnt[16]; ll cbase[16], csize[16];
  ll first[16],last[16],tot[16];
  for(int i=0;i<nn;i++){int n=ns[i];
    if(exh){lo[i]=2;hi[i]=XL; double L=log((double)XL); double pe=XL/L*(1+1/L+2/(L*L)); cbase[i]=(ll)(n*pe-XL)-100000000LL; csize[i]=(ll)(2*C0[n]+20000000LL)-cbase[i]; if(csize[i]<1)csize[i]=1;}
    else{double x=exp((double)n);lo[i]=(ll)(0.8*x);hi[i]=(ll)(1.2*x);cbase[i]=C0[n]-W;csize[i]=2*W+1;}
    cnt[i]=calloc(csize[i],2); if(hi[i]>LIM)LIM=hi[i]; first[i]=last[i]=-1; tot[i]=0;}
  ll sq=(ll)sqrt((double)LIM)+2;
  char*bs=malloc(sq+1); memset(bs,1,sq+1); bs[0]=bs[1]=0;
  for(ll i=2;i*i<=sq;i++)if(bs[i])for(ll j=i*i;j<=sq;j+=i)bs[j]=0;
  int nb=0; ll*bp=malloc(sizeof(ll)*(sq/2+10)); for(ll i=3;i<=sq;i+=2)if(bs[i])bp[nb++]=i;
  ll*nx=malloc(sizeof(ll)*nb);
  for(int j=0;j<nb;j++){ll q=bp[j]; nx[j]=(q*q-1)/2;}
  unsigned char*f=malloc(S);
  ll k=1; ll oob=0;
  // handle p=2
  for(int i=0;i<nn;i++) if(2>=lo[i]&&2<=hi[i]){ll d=(ll)ns[i]*1-2;ll o=d-cbase[i]; if(o>=0&&o<csize[i])cnt[i][o]++;}
  ll nseg=(LIM/(2LL*S))+1;
  for(ll sg=0;sg<nseg;sg++){
    ll low=sg*2LL*S; ll high=low+2LL*S;
    memset(f,1,S); if(sg==0)f[0]=0;
    for(int j=0;j<nb;j++){ll q=bp[j]; if(q*q>=high)break; ll x=nx[j]; ll bsg=sg*(ll)S; for(;x<bsg+S;x+=q)f[x-bsg]=0; nx[j]=x;}
    int active=0; for(int i=0;i<nn;i++) if(!(high<lo[i]||low>hi[i])) active=1;
    if(!active){ ll c=0; for(int i=0;i<S;i++)c+=f[i]; k+=c; continue;}
    for(int i=0;i<S;i++) if(f[i]){ ll p=low+2LL*i+1; k++;
      for(int t=0;t<nn;t++){ if(p<lo[t]||p>hi[t])continue; ll d=(ll)ns[t]*k-p; ll o=d-cbase[t];
        if(o<0||o>=csize[t])oob++; if(o>=0&&o<csize[t]){cnt[t][o]++; if(!exh&&o==W){tot[t]++; if(first[t]<0)first[t]=k; last[t]=k;}}}}
  }
  for(int t=0;t<nn;t++){ int best=0; ll bo=0; int nb2=0;
    for(ll o=0;o<csize[t];o++) if(cnt[t][o]>best){best=cnt[t][o];bo=o;}
    printf("n=%d max=%d at c=",ns[t],best);
    for(ll o=0;o<csize[t];o++) if(cnt[t][o]==best)printf("%lld ",cbase[t]+o);
    if(!exh)printf(" | claimed c=%lld count=%lld k:%lld..%lld edge: best at window edge? %s",C0[ns[t]],tot[t],first[t],last[t], (bo<50||bo>csize[t]-50)?"YES":"no");
    printf("\n");}
  printf("out-of-range=%lld\n",oob);
  return 0;}
