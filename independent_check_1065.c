/* Independent check for Erdos #1065 (separate Claude session): one odd-only bitset of primes up to X,
   then for each prime p<=X look up the odd part of p-1 (and its 3-free part) in the same bitset.
   No Miller-Rabin, no q-side sieve. Usage: my1065 X */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
static unsigned char *B; /* bit i <-> odd number 2i+1 is composite */
#define ISP(n) ((n)==2 || (((n)&1) && (n)>2 && !(B[(n)>>4]>>(((n)>>1)&7)&1)))
int main(int c,char**v){ u64 X=strtoull(v[1],0,10); u64 nb=(X>>4)+1; B=calloc(nb,1); if(!B){printf("nomem\n");return 1;}
  B[0]|=1; /* 1 not prime */
  for(u64 i=3;i*i<=X;i+=2) if(!(B[i>>4]>>((i>>1)&7)&1)) for(u64 j=i*i;j<=X;j+=2*i) B[j>>4]|=1<<((j>>1)&7);
  u64 ck=10,a1=0,a2=0,np=0;
  for(u64 p=3;p<=X;p+=2){ if(ISP(p)){
    np++; u64 m=p-1; while(!(m&1)) m>>=1; int in1=(m==1)||ISP(m); u64 m2=m; while(m2%3==0) m2/=3;
    int in2=in1||m2==1||ISP(m2); a1+=in1; a2+=in2; }
    while(ck<=X && p+2>ck){ printf("x=%llu pi-1=%llu A1=%llu A2=%llu\n",ck,np,a1,a2); fflush(stdout); ck*=10; } }
  return 0; }
