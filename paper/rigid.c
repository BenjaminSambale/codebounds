// For n parity-check columns in F_2^r (an [n,n-r,>=d] code C): coset leader weight distribution of C,
// and for every j the set of vectors of coset weight >= d-1 w.r.t. the shortened code (column j deleted).
// Usage: gcc -O3 -o rigid rigid.c && ./rigid 32 19 10 < par32.txt
// par32.txt: the 32 columns of a parity-check matrix of the [32,13,10] code with generator matrix gen32.txt
// (stored code from codetables.de); column j is a string of length 19, its i-th character is the entry in row i.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint32_t u32;
static int n,r,d; static u32 X[64]; static size_t N; static u32 *q1,*q2;
static void bfs(u32 *cols,int m,unsigned char *dist){
  memset(dist,255,N); dist[0]=0; size_t nc=1; q1[0]=0; int w=0;
  while(nc){ size_t nn=0; for(size_t a=0;a<nc;a++) for(int j=0;j<m;j++){ u32 s=q1[a]^cols[j]; if(dist[s]==255){dist[s]=w+1;q2[nn++]=s;} }
    w++; u32*tp=q1;q1=q2;q2=tp; nc=nn; } }
int main(int argc,char**argv){
  n=atoi(argv[1]); r=atoi(argv[2]); d=atoi(argv[3]); char buf[128];
  for(int j=0;j<n;j++){ if(scanf("%s",buf)!=1) return 2; X[j]=0; for(int i=0;i<r;i++) if(buf[i]=='1') X[j]|=1u<<i; }
  N=1u<<r; q1=malloc(N*4); q2=malloc(N*4); unsigned char *D=malloc(N);
  bfs(X,n,D); long cnt[64]={0}; for(size_t s=0;s<N;s++) cnt[D[s]]++;
  printf("coset leader weights of C:"); for(int w=0;w<64;w++) if(cnt[w]) printf(" %d:%ld",w,cnt[w]); printf("\n");
  for(int j=0;j<n;j++){ u32 Y[64]; int m=0; for(int i=0;i<n;i++) if(i!=j) Y[m++]=X[i];
    bfs(Y,m,D); long c=0; int orig=0; for(size_t s=0;s<N;s++) if(D[s]>=d-1){ c++; if(s==X[j]) orig=1; }
    printf("j=%d: %ld vectors of coset weight >= %d, contains deleted column: %d\n",j,c,d-1,orig); }
}
