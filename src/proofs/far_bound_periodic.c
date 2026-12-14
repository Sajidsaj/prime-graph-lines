// Far-regime bound U_far(n,P) (docs/PROOFS.md, T3): maximal chain over all residue-class choices r_p (1 <= r_p <= p-1, p <= P); window length from the exact deviation of the periodic count (rigorous), sieve-built A, OpenMP.
// usage: ./far_bound_periodic n P      e.g.  ./far_bound_periodic 3 11 (U=3)   ./far_bound_periodic 4 11 (U=8)   ./far_bound_periodic 5 13 (U=17)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
typedef long long ll;
int main(int argc,char**argv){
  int n=atoi(argv[1]), P=atoi(argv[2]);
  int pr[16],np=0; for(int p=2;p<=P;p++){int ok=1;for(int q=2;q*q<=p;q++)if(p%q==0)ok=0; if(ok)pr[np++]=p;}
  ll M=1,phi=1; double d=1; for(int i=0;i<np;i++){M*=pr[i];phi*=pr[i]-1;d*=1.0-1.0/pr[i];}
  if(d>=1.0/n){printf("density %.5f >= 1/n: P too small\n",d);return 1;}
  // enumerate tuples via mixed radix index over primes>2 (r_p in 1..p-1)
  ll ntup=phi; printf("n=%d P=%d M=%lld tuples=%lld d=%.5f\n",n,P,M,ntup,d); fflush(stdout);
  int best=0; ll worst_y0=0;
  #pragma omp parallel
  {
    int lbest=0; ll lw=0;
    int *C=malloc(sizeof(int)*(M+1)); unsigned char *A=malloc(M+1);
    #pragma omp for schedule(dynamic,16)
    for(ll id=0;id<ntup;id++){
      int r[16]; ll t=id; for(int i=0;i<np;i++){ if(pr[i]==2){r[i]=1;continue;} int m=pr[i]-1; r[i]=1+(int)(t%m); t/=m; }
      memset(A,1,M);
      for(int i=0;i<np;i++) for(ll x=r[i];x<M;x+=pr[i]) A[x]=0;
      int c=0; double dev=-1e18;
      for(ll x=0;x<M;x++){c+=A[x];C[x]=c; double dv=c-d*(double)x; if(dv>dev)dev=dv;}
      // y0: y/n+1 <= d*y + dev  => y <= (dev-1)/(1/n-d); use dev+1e-6 margin
      ll y0=(ll)((dev+1e-6-1.0)/(1.0/n-d))+2*n+10; if(y0>lw)lw=y0;
      // extend C beyond M periodically on the fly
      ll nc=y0/n+2;
      // G values range
      ll lo=(ll)n*C[0],hi=lo;  // value at q = 0 (the loop below includes q = 0)
      #define CC(x) ( C[(x)%M] + (int)(((x)/M)*phi) )
      for(ll q=0;q<=y0;q+=n){ll g=(ll)n*CC(q)-q; if(g<lo)lo=g; if(g>hi)hi=g;}
      ll W=hi-lo+1; int *fw=calloc(W+2,sizeof(int)); int tb=0;
      for(ll q=0;q<=y0;q+=n){
        if(!A[q%M])continue; int v;
        if(q==0)v=1; else { ll H=(ll)n*CC(q-1)-q+n; ll idx=H-lo; if(idx>=W)idx=W-1; v=0;
          if(idx>=0) for(ll i=idx+1;i>0;i-=i&-i) if(fw[i]>v)v=fw[i];
          if(v==0)continue; v++; }
        if(v>tb)tb=v; ll g=(ll)n*CC(q)-q-lo; for(ll i=g+1;i<=W;i+=i&-i) if(fw[i]<v)fw[i]=v; }
      free(fw); if(tb>lbest)lbest=tb;
    }
    #pragma omp critical
    { if(lbest>best)best=lbest; if(lw>worst_y0)worst_y0=lw; }
  }
  printf("U_far(%d)=%d points; max y0 over tuples=%lld\n",n,best,worst_y0);
  return 0;}
