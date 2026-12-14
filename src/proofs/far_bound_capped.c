// Far-regime bound U_far(n,P) with window cap Y (docs/PROOFS.md, T3): Y must be a proven upper bound on the span of any line (Y(n) of T1, or the reach printed by an earlier run with smaller P).
// usage: ./far_bound_capped n P Y   e.g. ./far_bound_capped 5 17 41651 (U=11, reach 340).  Reports U_far = max chain length and the largest reachable chain position (a new proven span bound).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
typedef long long ll;
int main(int argc,char**argv){
  int n=atoi(argv[1]), P=atoi(argv[2]); ll Y=atoll(argv[3]);
  int pr[16],np=0; for(int p=2;p<=P;p++){int ok=1;for(int q=2;q*q<=p;q++)if(p%q==0)ok=0; if(ok)pr[np++]=p;}
  ll ntup=1; for(int i=0;i<np;i++) ntup*=pr[i]-1;
  printf("n=%d P=%d Ycap=%lld tuples=%lld\n",n,P,Y,ntup); fflush(stdout);
  int best=0; ll maxreach=0;
  #pragma omp parallel
  {
    int lbest=0; ll lreach=0;
    int *C=malloc(sizeof(int)*(Y+2)); unsigned char *A=malloc(Y+2);
    ll nm=Y/n+2; int *fw;
    #pragma omp for schedule(dynamic,256)
    for(ll id=0;id<ntup;id++){
      int r[16]; ll t=id; for(int i=0;i<np;i++){int m=pr[i]-1; r[i]=1+(int)(t%m); t/=m;}
      memset(A,1,Y+1);
      for(int i=0;i<np;i++) for(ll x=r[i];x<=Y;x+=pr[i]) A[x]=0;
      int c=0; for(ll x=0;x<=Y;x++){c+=A[x];C[x]=c;}
      ll lo=(ll)n*C[0],hi=lo;  // value at q = 0 (the loop below includes q = 0)
      for(ll q=0;q<=Y;q+=n){ll g=(ll)n*C[q]-q; if(g<lo)lo=g; if(g>hi)hi=g;}
      ll W=hi-lo+1; fw=calloc(W+2,sizeof(int)); int tb=0;
      for(ll q=0;q<=Y;q+=n){
        if(!A[q])continue; int v;
        if(q==0)v=1; else { ll H=(ll)n*C[q-1]-q+n; ll idx=H-lo; if(idx>=W)idx=W-1; v=0;
          if(idx>=0) for(ll i=idx+1;i>0;i-=i&-i) if(fw[i]>v)v=fw[i];
          if(v==0)continue; v++; if(q>lreach)lreach=q; }
        if(v>tb)tb=v; ll g=(ll)n*C[q]-q-lo; for(ll i=g+1;i<=W;i+=i&-i) if(fw[i]<v)fw[i]=v; }
      free(fw); if(tb>lbest)lbest=tb;
    }
    #pragma omp critical
    { if(lbest>best)best=lbest; if(lreach>maxreach)maxreach=lreach; }
  }
  printf("U_far(%d)=%d points; largest reachable chain position (span bound)=%lld\n",n,best,maxreach);
  return 0;}
