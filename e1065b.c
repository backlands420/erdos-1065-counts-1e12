/* Erdos #1065 method B (independent of A): count from the q side.
   For every multiplier a = 2^u 3^v (u>=1), double-sieve the q-range: q prime AND a*q+1 prime, a*q+1 <= X.
   A1(X) = sum_{u>=1, v=0} #{odd prime q} + #{Fermat primes 2^(2^j)+1 <= X}
   A2(X) = A1(X) + sum_{u>=1, v>=1} #{prime q>=5} + #{primes p<=X with p-1 = 2^u 3^v, v>=1}
   Representation is unique (q = largest-prime-free part), so no double counting. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef long long ll; typedef unsigned long long ull; typedef __int128 i128;
static ll X; static ll *P; static int nP;
static int isprime_small(ll n){ if(n<2) return 0; for(ll d=2; d*d<=n; d++) if(n%d==0) return 0; return 1; }
static ll inv(ll a, ll m){ ll t=0,nt=1,r=m,nr=a%m; while(nr){ ll q=r/nr, tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp;} if(t<0)t+=m; return t; }
typedef struct{ ll a; ll qmin; ll cnt; } task_t;
static task_t T[4096]; static int nT; static int next_t=0; static pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
#define S (1LL<<25)
static void *worker(void *arg){ unsigned char *bq=malloc(S), *bp=malloc(S); ll *roots=malloc(sizeof(ll)*nP);
  for(;;){ pthread_mutex_lock(&mu); int i=next_t++; pthread_mutex_unlock(&mu); if(i>=nT) break;
    ll a=T[i].a, qmax=(X-1)/a, cnt=0;
    for(int j=0;j<nP;j++){ ll r=P[j]; roots[j] = (a%r==0)? -1 : (r - inv(a%r, r))%r; } /* a*q+1==0 mod r  <=> q == -a^{-1} */
    for(ll Q0=0; Q0<=qmax; Q0+=S){ ll Q1=Q0+S; if(Q1>qmax+1) Q1=qmax+1; ll len=Q1-Q0;
      memset(bq,1,len); memset(bp,1,len);
      for(ll q=Q0;q<Q1 && q<2;q++) bq[q-Q0]=0;
      for(int j=0;j<nP;j++){ ll r=P[j]; if(r*r>Q1) break; ll st=r*r; if(st<Q0) st=(Q0+r-1)/r*r; for(ll m=st;m<Q1;m+=r) bq[m-Q0]=0; }
      for(int j=0;j<nP;j++){ ll r=P[j]; if((i128)r*r > (i128)a*(Q1-1)+1) break; if(roots[j]<0) continue;
        ll st = Q0 + ((roots[j]-Q0%r)%r + r)%r;
        for(ll q=st;q<Q1;q+=r){ if(a*q+1!=r) bp[q-Q0]=0; } }
      for(ll k=0;k<len;k++) if(bq[k]&&bp[k]){ ll q=Q0+k; if(q>=T[i].qmin) cnt++; }
    }
    T[i].cnt=cnt; }
  return 0; }
int main(int argc,char**argv){ X=atoll(argv[1]); int NT=atoi(argv[2]);
  ll r=(ll)sqrtl((long double)X)+10; char*s=calloc(r+1,1); P=malloc(sizeof(ll)*r); for(ll i=2;i<=r;i++) if(!s[i]){P[nP++]=i; for(ll j=i*i;j<=r;j+=i) s[j]=1;}
  for(ll a2=2; a2<X; a2*=2) for(ll a=a2; a<X; a*=3){ T[nT].a=a; T[nT].qmin = (a==a2)? 3 : 5; nT++; }
  pthread_t th[64]; for(int t=0;t<NT;t++) pthread_create(&th[t],0,worker,0); for(int t=0;t<NT;t++) pthread_join(th[t],0);
  ll A1=0, add=0; for(int i=0;i<nT;i++){ ll a=T[i].a; ll t=a; while(t%2==0)t/=2; if(t==1) A1+=T[i].cnt; else add+=T[i].cnt; }
  ll ferm=0; for(ll e=1; e<=62; e*=2){ ll f=(1LL<<e)+1; if(e<63 && f<=X && isprime_small(f)) ferm++; } A1+=ferm;
  ll smooth=0; for(ll a2=2; a2<X; a2*=2) for(ll a=a2*9; a+1<=X; a*=3) if(isprime_small(a+1)) smooth++;
  add+=smooth;
  printf("B X=%lld A1=%lld A2=%lld diff=%lld (fermat=%lld, 3-smooth p-1 with v>=2: %lld)\n",X,A1,A1+add,add,ferm,smooth); }
