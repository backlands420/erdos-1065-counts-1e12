// Erdos #1065 method A: for each prime p<=N (segmented sieve), strip 2s (and 3s) from p-1, test remaining m: m==1 or prime (Miller-Rabin).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef unsigned long long u64; typedef __uint128_t u128;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isprime64(u64 n){ if(n<2)return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){if(n==sp[i])return 1; if(n%sp[i]==0)return 0;}
  u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;} static const u64 B[]={2,325,9375,28178,450775,9780504,1795265022};
  for(int i=0;i<7;i++){u64 a=B[i]%n; if(!a)continue; u64 x=powmod(a,d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulmod(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static u64 N; static u64*bp; static size_t nbp; static u64 ck[64]; static int nck;
typedef struct{u64 lo,hi,c1[64],c2[64],np[64]; u64 k1[64], v2[64]; u64 last1,last2,first1,first2,gap1,gap2,g1a,g2a; } J_t;
static void*work(void*a){J_t*J=a; const u64 S=1ULL<<24; unsigned char*seg=malloc(S); J->last1=J->last2=0; J->first1=J->first2=0;
  for(u64 L=J->lo;L<J->hi;L+=S){u64 H=L+S; if(H>J->hi)H=J->hi; memset(seg,1,H-L);
    for(size_t i=0;i<nbp;i++){u64 q=bp[i]; if(q*q>=H)break; u64 st=(L+q-1)/q*q; if(st<q*q)st=q*q; for(u64 m=st;m<H;m+=q)seg[m-L]=0;}
    for(u64 p=(L<3?3:L);p<H;p++){ if(!seg[p-L])continue; int ci=0; while(ci<nck&&ck[ci]<p)ci++;
      for(int c=ci;c<nck;c++)J->np[c]++;
      u64 m=p-1; int u=0; while(!(m&1)){m>>=1;u++;}
      int in1=(m==1)||isprime64(m);
      u64 m2=m; int v=0; while(m2%3==0){m2/=3;v++;}
      int in2=in1 || (m2==1) || (v>0 && isprime64(m2));
      if(in1){ for(int c=ci;c<nck;c++)J->c1[c]++; int k=(m==1)?u-1:u; J->k1[k]++; if(J->last1){u64 g=p-J->last1; if(g>J->gap1){J->gap1=g;J->g1a=J->last1;}} else J->first1=p; J->last1=p; }
      if(in2){ for(int c=ci;c<nck;c++)J->c2[c]++; if(!in1) J->v2[v]++; if(J->last2){u64 g=p-J->last2; if(g>J->gap2){J->gap2=g;J->g2a=J->last2;}} else J->first2=p; J->last2=p; }
    }} free(seg); return 0;}
int main(int argc,char**argv){N=strtoull(argv[1],0,10); int NT=atoi(argv[2]);
  for(u64 c=10;c<=N;c*=10)ck[nck++]=c; if(nck==0||ck[nck-1]!=N)ck[nck++]=N;
  u64 r=(u64)sqrtl((long double)N)+2; unsigned char*s=calloc(r+1,1); bp=malloc(8*(r+10)); for(u64 i=2;i<=r;i++) if(!s[i]){bp[nbp++]=i; for(u64 j=i*i;j<=r;j+=i)s[j]=1;}
  J_t*J=calloc(NT,sizeof(J_t)); pthread_t T[64];
  for(int t=0;t<NT;t++){J[t].lo=(N+1)/NT*t; J[t].hi=(t==NT-1)?N+1:(N+1)/NT*(t+1); pthread_create(&T[t],0,work,&J[t]);}
  u64 c1[64]={0},c2[64]={0},np[64]={0},k1[64]={0},v2[64]={0}; u64 G1=0,G1a=0,G2=0,G2a=0, prev1=0,prev2=0;
  for(int t=0;t<NT;t++){pthread_join(T[t],0); for(int c=0;c<nck;c++){c1[c]+=J[t].c1[c];c2[c]+=J[t].c2[c];np[c]+=J[t].np[c];} for(int i=0;i<64;i++){k1[i]+=J[t].k1[i];v2[i]+=J[t].v2[i];}
    if(J[t].gap1>G1){G1=J[t].gap1;G1a=J[t].g1a;} if(prev1&&J[t].first1&&J[t].first1-prev1>G1){G1=J[t].first1-prev1;G1a=prev1;} if(J[t].last1)prev1=J[t].last1;
    if(J[t].gap2>G2){G2=J[t].gap2;G2a=J[t].g2a;} if(prev2&&J[t].first2&&J[t].first2-prev2>G2){G2=J[t].first2-prev2;G2a=prev2;} if(J[t].last2)prev2=J[t].last2; }
  for(int c=0;c<nck;c++) printf("x=%llu pi_odd(primes 3..x)=%llu A1=%llu A2=%llu diff=%llu\n",ck[c],np[c],c1[c],c2[c],c2[c]-c1[c]);
  printf("maxgap A1: %llu after %llu\nmaxgap A2: %llu after %llu\n",G1,G1a,G2,G2a);
  printf("k-dist A1:"); for(int i=0;i<64;i++) if(k1[i]) printf(" %d:%llu",i,k1[i]); printf("\nv-dist added:"); for(int i=0;i<64;i++) if(v2[i]) printf(" %d:%llu",i,v2[i]); printf("\n"); }
