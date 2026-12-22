// profile_dump - count profile m_n(c) = #{k : n*k - p_k = c, flo*e^n <= p_k <= fhi*e^n} for ALL c in [clo, chi]; prints "c count" for every level with count > 0.
//   usage: ./profile_dump n flo fhi clo chi [checkpoint_file]       e.g. ./profile_dump 25 0.90 1.10 3142846011 3144046011
//   With a checkpoint file the state (segment, k, counters, sieve offsets, maximum) is saved every 8192 segments (about 17 GB of numbers) and a restart resumes from it.
// The index k is the true prime index (all primes below the window are counted by the sieve), so this is exact for the window.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
#define S (1<<20)
int main(int argc,char**argv){
  int n=atoi(argv[1]); double flo=atof(argv[2]),fhi=atof(argv[3]); ll clo=atoll(argv[4]), chi=atoll(argv[5]);
  double x0=exp((double)n); ll lo=(ll)(flo*x0), hi=(ll)(fhi*x0); ll csize=chi-clo+1;
  unsigned short*cnt=calloc(csize,sizeof(unsigned short)); if(!cnt){fprintf(stderr,"alloc\n");return 1;}
  ll sq=(ll)sqrt((double)hi)+2; char*bs=malloc(sq+1); memset(bs,1,sq+1); bs[0]=bs[1]=0;
  for(ll i=2;i*i<=sq;i++)if(bs[i])for(ll j=i*i;j<=sq;j+=i)bs[j]=0;
  int nb=0; ll*bp=malloc(sizeof(ll)*(sq/2+10)); for(ll i=3;i<=sq;i+=2)if(bs[i])bp[nb++]=i;
  ll*nx=malloc(sizeof(ll)*nb); for(int j=0;j<nb;j++){ll q=bp[j]; nx[j]=(q*q-1)/2;}
  unsigned char*f=malloc(S); ll k=1; ll nseg=hi/(2LL*S)+1; ll inwin=0; ll maxh=-(1LL<<62), maxp=0, maxk=0; ll sg0=0;
  const char*ck=argc>6?argv[6]:NULL;
  if(ck){ FILE*cf=fopen(ck,"rb"); if(cf){ ll hd[8]; if(fread(hd,sizeof(ll),8,cf)==8 && hd[0]==n && hd[6]==nb && hd[7]==csize){ sg0=hd[1]; k=hd[2]; inwin=hd[3]; maxh=hd[4]; maxp=hd[5];
        if(fread(&maxk,sizeof(ll),1,cf)!=1 || fread(nx,sizeof(ll),nb,cf)!=(size_t)nb || fread(cnt,sizeof(unsigned short),csize,cf)!=(size_t)csize){fprintf(stderr,"bad checkpoint\n");return 1;}
        fprintf(stderr,"resumed at segment %lld\n",sg0); } fclose(cf);} }
  for(ll sg=sg0;sg<nseg;sg++){
    if(ck && sg>sg0 && (sg&8191)==0){ char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",ck); FILE*cf=fopen(tmp,"wb"); if(cf){ ll hd[8]={n,sg,k,inwin,maxh,maxp,nb,csize}; fwrite(hd,sizeof(ll),8,cf); fwrite(&maxk,sizeof(ll),1,cf); fwrite(nx,sizeof(ll),nb,cf); fwrite(cnt,sizeof(unsigned short),csize,cf); fclose(cf); rename(tmp,ck);} }
    ll low=sg*2LL*S, high=low+2LL*S; memset(f,1,S); if(sg==0)f[0]=0;
    ll bsg=sg*(ll)S;
    for(int j=0;j<nb;j++){ll q=bp[j]; if(q*q>=high)break; ll x=nx[j]; for(;x<bsg+S;x+=q)f[x-bsg]=0; nx[j]=x;}
    if(high<lo){ ll c=0; for(int i=0;i<S;i++)c+=f[i]; k+=c; continue; }
    for(int i=0;i<S;i++) if(f[i]){ ll p=low+2LL*i+1; k++; if(p>hi)continue; { ll hh=(ll)n*k-p; if(hh>maxh){maxh=hh;maxp=p;maxk=k;} } if(p<lo)continue; inwin++;
      ll o=(ll)n*k-p-clo; if(o<0||o>=csize)continue; if(cnt[o]<65535)cnt[o]++; }
    if((sg&1023)==0){ fprintf(stderr,"seg %lld/%lld\n",sg,nseg); }
  }
  fprintf(stderr,"primes in window %lld, last k=%lld\n",inwin,k); printf("MAXH %lld at p=%lld k=%lld (sieved to %lld)\n",maxh,maxp,maxk,hi);
  for(ll o=0;o<csize;o++) if(cnt[o]) printf("%lld %d\n",clo+o,(int)cnt[o]);
  return 0;}
