// Lower convex hull of the prime number graph (k, p_k) for p <= LIMIT; counts vertices ("convex primes") up to 10^j
// and prints c_hull(n)=max_k(n*k-p_k) with the vertex (and a second vertex if the maximum is attained twice).  Collinear points are dropped (cross <= 0 pops) => vertices only.
// usage: ./hull LIMIT      e.g. ./hull 2e9 (about 30 s) or ./hull 1.3e11 (about 17 min, 5.3e9 primes; covers c_hull(n) for n <= 24).  Also writes vertices.txt.
// Needs a 128-bit integer type (gcc/clang on 64-bit).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
static ll *sk,*sp; static ll top=0;
static inline __int128 cross(ll k1,ll p1,ll k2,ll p2,ll k3,ll p3){ return (__int128)(k2-k1)*(p3-p1)-(__int128)(p2-p1)*(k3-k1); }
int main(int argc,char**argv){
  ll LIMIT=(ll)atof(argv[1]);
  ll S=1<<26; // segment size (odd-only would be better, keep simple)
  int rt=(int)sqrt((double)LIMIT)+2; char*small=calloc(rt+1,1); int*bp=malloc(sizeof(int)*rt); int nb=0;
  for(int i=2;i<=rt;i++){ if(!small[i]){ bp[nb++]=i; for(ll j=(ll)i*i;j<=rt;j+=i) small[j]=1; } }
  sk=malloc(sizeof(ll)*2000000); sp=malloc(sizeof(ll)*2000000);
  char*seg=malloc(S); ll k=0;
  for(ll lo=0; lo<=LIMIT; lo+=S){
    ll hi=lo+S-1; if(hi>LIMIT)hi=LIMIT; memset(seg,0,hi-lo+1);
    for(int i=0;i<nb;i++){ ll p=bp[i]; if(p*p>hi)break; ll st=((lo+p-1)/p)*p; if(st<p*p)st=p*p; for(ll j=st;j<=hi;j+=p) seg[j-lo]=1; }
    for(ll x=lo;x<=hi;x++){ if(x<2||seg[x-lo])continue; k++;
      while(top>=2 && cross(sk[top-2],sp[top-2],sk[top-1],sp[top-1],k,x)<=0) top--;
      sk[top]=k; sp[top]=x; top++; }
  }
  fprintf(stderr,"primes=%lld hull vertices=%lld\n",k,top);
  // vertex counts below 10^j (equal to the counts for the true hull only while 10^j is well below LIMIT; McNew 2018, Section 5, lists 3 6 12 22 36 65 121 223 413 756 1409 for j = 1..11)
  printf("convex primes (hull vertices) with p <= 10^j:");
  for(int j=1;j<=13;j++){ double x=pow(10.0,j); if(x>(double)LIMIT)break; ll c=0; for(ll i=0;i<top;i++) if((double)sp[i]<=x) c++; printf(" %lld",c); }
  printf("\n");
  // support function c_hull(n) = max_k (n*k - p_k) over the hull vertices; a value is rigorous only if exp(n+1.5) <= LIMIT (Rosser-Schoenfeld, see docs/PROOFS.md)
  printf("n c_hull k_first p_first k_second p_second rigorous\n");
  for(int n=1;n<=30;n++){ if(exp((double)n-1.5)>(double)LIMIT)break;
    ll best=-(1LL<<62), bi=-1, bj=-1;
    for(ll i=0;i<top;i++){ ll v=(ll)n*sk[i]-sp[i]; if(v>best){best=v;bi=i;bj=-1;} else if(v==best) bj=i; }
    printf("%d %lld %lld %lld ",n,best,sk[bi],sp[bi]);
    if(bj>=0) printf("%lld %lld ",sk[bj],sp[bj]); else printf("- - ");
    printf("%s\n", exp((double)n+1.5)<=(double)LIMIT ? "yes" : "NO");
  }
  FILE*f=fopen("vertices.txt","w"); for(ll i=0;i<top;i++) fprintf(f,"%lld %lld\n",sk[i],sp[i]); fclose(f);
  return 0;}
