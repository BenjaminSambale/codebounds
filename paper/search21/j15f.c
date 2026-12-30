/* j15f: j15c with lookup tables for the 140050 lines of PG(4,7) (about 2.5 times faster) and the environment variable
   SPLIT (SPLIT=i: only the i-th child of the root, SPLIT=none: only the branch without further points in the
   hyperplane of the root).  Used as j15e (without SPLIT) for the classes 8..40 and with SPLIT for the classes 5 and 6
   (logs/c21_c<j>_<i>.log).  The environment variables PROBE and ESTIMATE print the branching at the root and Knuth's
   estimate of the size of the tree.  Compile: gcc -O2 -o j15f j15f.c -lm; cp j15f j15e */
/* Case j = 15 of the search for a [21,16,5]_7 code: 21 points of PG(4,7), any four linearly independent, such that
   the hyperplane H: x5 = 0 contains the 6 points A of prep15.txt and every hyperplane contains at most 6 points
   (hyperplanes with 7 or 8 points are excluded by the cases j = 13, 14, more by the bounds of codetables).
   The 15 points outside H: the first is (0,0,0,0,1) (translations), the second runs over representatives of the classes
   of pairs under the group G of prep15.txt (classes LO..HI-1 in the order of their first point), with the points of
   earlier pair classes excluded; then depth-first search in index order with exact forward checking (lines and planes
   spanned by chosen points, hyperplanes with 6 chosen points).  Pencils: for a plane E of H with at least two points of A,
   and for every plane E spanned by three chosen points, all further points lie in the 8 hyperplanes through E outside E,
   and each of them takes at most 6 - (current count) further points.  This gives a bound, and a hyperplane of a pencil
   that must take a further point (or else one with few candidates) is used for branching: its candidates in turn,
   each branch excluding the earlier ones (and a branch without further points in it if it is not forced).
   Usage: j15 LO HI [N [CAP [MAXSOL]]]   (defaults 21, 6, 0 = all; N and CAP other than 21, 6 for tests) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>
#define P 7
#define K 5
#define NP 2801
#define NV 16807
#define W 44
#define NB 24
static int NT=21, CAP=6, MAXSOL=0;
typedef struct { uint64_t w[W]; } bs;
static inline void bset(bs *b,int x){b->w[x>>6]|=1ULL<<(x&63);}
static inline int bget(const bs *b,int x){return (b->w[x>>6]>>(x&63))&1;}
static int pts[NP][K], idxt[NV];
static int enc(const int *v){int c=0;for(int i=K-1;i>=0;i--)c=c*P+v[i];return c;}
static int ptof(const int *v){return idxt[enc(v)];}
static void line_slow(bs *b,int x,int y){int v[K];for(int a=0;a<P;a++){for(int t=0;t<K;t++)v[t]=(a*pts[x][t]+pts[y][t])%P;int i=ptof(v);if(i>=0)bset(b,i);}bset(b,x);}
/* line tables: lid[x*NP+y] = index of the line through x != y, lpts[l] its 8 points, lhp[l] its 57 hyperplanes */
#define NL 140050
static int *lid; static short (*lpts)[8], (*lhp)[57];
static inline void line_into(bs *b,int x,int y){const short *p=lpts[lid[x*NP+y]];for(int i=0;i<8;i++)bset(b,p[i]);}
static void plane_into(bs *b,int x,int y,int z){const short *p=lpts[lid[x*NP+y]];
  for(int i=0;i<8;i++){const short *q=lpts[lid[z*NP+p[i]]];for(int k=0;k<8;k++)bset(b,q[k]);}}
static short hp_of[NP][400], pt_of[NP][400];
typedef struct { bs blk, cand; unsigned char hc[NP]; short hcand[NP]; int T[NB], nt, npen; } state;
#define MAXPEN 4096
static short pen[MAXPEN][8]; static bs hpbs[NP];
static void pencil_of(int x,int y,int z,short *out);
static void add_point(state *s,int x){
  for(int i=0;i<s->nt;i++){line_into(&s->blk,x,s->T[i]);for(int j=i+1;j<s->nt;j++)plane_into(&s->blk,x,s->T[i],s->T[j]);}
  for(int i=0;i<s->nt;i++)for(int j=i+1;j<s->nt;j++){if(s->npen>=MAXPEN){fprintf(stderr,"pencils\n");exit(1);}pencil_of(x,s->T[i],s->T[j],pen[s->npen++]);}
  bset(&s->blk,x);s->T[s->nt++]=x;
  for(int k=0;k<400;k++){int h=hp_of[x][k];if(++s->hc[h]==CAP)for(int m=0;m<400;m++)bset(&s->blk,pt_of[h][m]);}}
/* remove the points of mask from the candidates, keeping hcand[h] = number of candidates on hyperplane h */
static void remove_cand(state *s,const bs *mask){
  for(int i=0;i<W;i++){uint64_t m=s->cand.w[i]&mask->w[i];s->cand.w[i]&=~m;
    while(m){int x=i*64+__builtin_ctzll(m);m&=m-1;for(int k=0;k<400;k++)s->hcand[hp_of[x][k]]--;}}}
static void set_cand(state *s){memset(s->hcand,0,sizeof s->hcand);
  for(int x=0;x<NP;x++)if(bget(&s->cand,x))for(int k=0;k<400;k++)s->hcand[hp_of[x][k]]++;}
static int ne; static int ehp[80][7]; static unsigned char ehk[80][NP]; /* hyperplane index 0..6 of affine x for plane e */
static long long nodes[NB+1], sols=0, tick=0; static time_t t0, tlast; static int c0cur, topdepth=-1;
static inline int popand(const bs *a,const bs *b){int c=0;for(int i=0;i<W;i++)c+=__builtin_popcountll(a->w[i]&b->w[i]);return c;}
static void pencil_of(int x,int y,int z,short *out){ /* the 8 hyperplanes containing the plane spanned by x,y,z */
  const short *h=lhp[lid[x*NP+y]];int n=0;for(int i=0;i<57;i++)if(bget(&hpbs[h[i]],z)){if(n>=8){fprintf(stderr,"pencil\n");exit(1);}out[n++]=h[i];}
  if(n!=8){fprintf(stderr,"pencil %d\n",n);exit(1);}}
static int need_of(const state *s){return NT-s->nt;}
/* returns 0 if a pencil shows infeasibility; otherwise the hyperplane to branch on in *bh and whether it is forced */
static int analyse(const state *s,int *bh,int *forced){
  int R=need_of(s);int ncand=0;for(int i=0;i<W;i++)ncand+=__builtin_popcountll(s->cand.w[i]);if(ncand<R)return 0;
  int best=-1,bestc=1<<30,bestf=0;
  for(int p=0;p<s->npen;p++){int c[8],m[8],sum=0;
    for(int k=0;k<8;k++){int h=pen[p][k];int cap=CAP-s->hc[h];c[k]=cap>0?s->hcand[h]:0;m[k]=c[k]<cap?c[k]:cap;sum+=m[k];}
    if(sum<R)return 0;int slack=sum-R;
    for(int k=0;k<8;k++){if(!c[k])continue;int f=m[k]-slack>0;
      if((f&&!bestf)||(f==bestf&&c[k]<bestc)){best=pen[p][k];bestc=c[k];bestf=f;}}}
  *bh=best;*forced=bestf;return 1;}
static void dfs(const state *s,const int *cand,int nc){
  nodes[s->nt]++;
  if(++tick%1000==0&&time(NULL)-tlast>=300){tlast=time(NULL);printf("  progress depth %d c0 %d, nodes by depth",s->nt,c0cur);
    for(int d=8;d<=NT;d++)printf(" %lld",nodes[d]);printf(", %lds\n",(long)(tlast-t0));fflush(stdout);}
  if(s->nt==NT){sols++;printf("SOLUTION");for(int i=0;i<NT;i++){printf(" ");for(int t=0;t<K;t++)printf("%d",pts[s->T[i]][t]);}printf("\n");fflush(stdout);if(MAXSOL&&sols>=MAXSOL){printf("STOP\n");exit(0);}return;}
  int bh,forced;if(!analyse(s,&bh,&forced))return;
  if(bh<0)return; /* no candidates in any pencil hyperplane: cannot happen with R > 0 */
  state *ns=malloc(sizeof(state));bs ex;memset(&ex,0,sizeof ex);
  int top=(topdepth<0);if(top)topdepth=s->nt;int cc=0;
  if(top&&getenv("PROBE")){int n=0;for(int x=0;x<NP;x++)if(bget(&hpbs[bh],x)&&bget(&s->cand,x))n++;int nc=0;for(int i=0;i<W;i++)nc+=__builtin_popcountll(s->cand.w[i]);
    printf("PROBE root branching: %d candidates in hyperplane %d, forced %d, %d candidates in all\n",n,bh,forced,nc);fflush(stdout);topdepth=-1;free(ns);return;}
  /* SPLIT=i: at the root only the i-th child; SPLIT=none: at the root only the branch without further points in bh */
  const char *sp=top?getenv("SPLIT"):NULL;int spi=sp?(strcmp(sp,"none")==0?-1:atoi(sp)):-2;
  if(sp){int n=0;for(int x=0;x<NP;x++)if(bget(&hpbs[bh],x)&&bget(&s->cand,x))n++;printf("ROOT %d children, forced %d, running %s\n",n,forced,sp);fflush(stdout);}
  for(int x=0;x<NP;x++){if(!bget(&hpbs[bh],x)||!bget(&s->cand,x))continue;
    if(s->nt==topdepth)c0cur=cc;int me=cc++;
    if(sp&&me!=spi){bset(&ex,x);continue;}
    *ns=*s;remove_cand(ns,&ex);bset(&ex,x);
    add_point(ns,x);remove_cand(ns,&ns->blk);
    dfs(ns,NULL,0);}
  if(!forced&&(!sp||spi==-1)){*ns=*s;remove_cand(ns,&hpbs[bh]);dfs(ns,NULL,0);}
  if(top)topdepth=-1;
  free(ns);}
/* Knuth's estimator: random path from s; returns the estimated number of nodes of the subtree */
static double probe(const state *s0){
  state *s=malloc(sizeof(state)),*ns=malloc(sizeof(state));*s=*s0;double est=1,w=1;
  for(;;){if(s->nt==NT)break;int bh,forced;if(!analyse(s,&bh,&forced)||bh<0)break;
    int cs[NP],n=0;for(int x=0;x<NP;x++)if(bget(&hpbs[bh],x)&&bget(&s->cand,x))cs[n++]=x;
    int nch=n+(forced?0:1);if(nch==0)break;int r=rand()%nch;w*=nch;est+=w;
    *ns=*s;
    if(r<n){bs ex;memset(&ex,0,sizeof ex);for(int i=0;i<r;i++)bset(&ex,cs[i]);remove_cand(ns,&ex);add_point(ns,cs[r]);remove_cand(ns,&ns->blk);}
    else remove_cand(ns,&hpbs[bh]);
    state *t=s;s=ns;ns=t;}
  free(s);free(ns);return est;}
static int uf(int *u,int x){while(u[x]!=x){u[x]=u[u[x]];x=u[x];}return x;}
static void uj(int *u,int a,int b){a=uf(u,a);b=uf(u,b);if(a!=b){if(a<b)u[b]=a;else u[a]=b;}}
int main(int argc,char **argv){
  int LO=argc>1?atoi(argv[1]):0,HI=argc>2?atoi(argv[2]):1<<30;if(argc>3)NT=atoi(argv[3]);if(argc>4)CAP=atoi(argv[4]);if(argc>5)MAXSOL=atoi(argv[5]);
  for(int c=0;c<NV;c++)idxt[c]=-1;int np=0;
  for(int c=1;c<NV;c++){int v[K],x=c;for(int i=0;i<K;i++){v[i]=x%P;x/=P;}int f=0;while(!v[f])f++;if(v[f]!=1)continue;
    memcpy(pts[np],v,sizeof v);for(int s=1;s<P;s++){int w[K];for(int i=0;i<K;i++)w[i]=s*v[i]%P;idxt[enc(w)]=np;}np++;}
  {int cnt[NP];memset(cnt,0,sizeof cnt);int c2[NP];memset(c2,0,sizeof c2);
   for(int h=0;h<NP;h++)for(int x=0;x<NP;x++){int s=0;for(int i=0;i<K;i++)s+=pts[h][i]*pts[x][i];if(s%P==0){pt_of[h][cnt[h]++]=x;hp_of[x][c2[x]++]=h;}}
   for(int h=0;h<NP;h++)if(cnt[h]!=400||c2[h]!=400){fprintf(stderr,"incidence\n");return 1;}
   for(int h=0;h<NP;h++){memset(&hpbs[h],0,sizeof(bs));for(int m=0;m<400;m++)bset(&hpbs[h],pt_of[h][m]);}}
  lid=malloc(sizeof(int)*NP*NP);lpts=malloc(sizeof(short[8])*NL);lhp=malloc(sizeof(short[57])*NL);
  for(long i=0;i<(long)NP*NP;i++)lid[i]=-1;
  {int nl=0;for(int x=0;x<NP;x++)for(int y=x+1;y<NP;y++){if(lid[x*NP+y]>=0)continue;
     bs b;memset(&b,0,sizeof b);line_slow(&b,x,y);int k=0;for(int z=0;z<NP;z++)if(bget(&b,z))lpts[nl][k++]=z;
     if(k!=8){fprintf(stderr,"line\n");return 1;}
     for(int a=0;a<8;a++)for(int c=0;c<8;c++)if(a!=c)lid[lpts[nl][a]*NP+lpts[nl][c]]=nl;
     int m=0;for(int h=0;h<NP;h++){int ok=1;for(int a=0;a<2&&ok;a++)if(!bget(&hpbs[h],lpts[nl][a]))ok=0;if(ok){if(m>=57){fprintf(stderr,"lhp\n");return 1;}lhp[nl][m++]=h;}}
     if(m!=57){fprintf(stderr,"lhp %d\n",m);return 1;}nl++;}
   if(nl!=NL){fprintf(stderr,"nl %d\n",nl);return 1;}}
  FILE *f=fopen("prep15.txt","r");int na;if(fscanf(f,"%d",&na)!=1)return 1;int A[8];
  for(int i=0;i<na;i++){int v[K];for(int t=0;t<K;t++)if(fscanf(f,"%d",&v[t])!=1)return 1;A[i]=ptof(v);}
  int ng;if(fscanf(f,"%d",&ng)!=1)return 1;int (*G)[K][K]=malloc(sizeof(int[K][K])*ng);
  for(int g=0;g<ng;g++)for(int i=0;i<K*K;i++)if(fscanf(f,"%d",&G[g][i/K][i%K])!=1)return 1;fclose(f);
  int *perm=malloc(sizeof(int)*ng*NP);
  for(int g=0;g<ng;g++)for(int x=0;x<NP;x++){int w[K];for(int i=0;i<K;i++){int s=0;for(int j=0;j<K;j++)s+=G[g][i][j]*pts[x][j];w[i]=s%P;}perm[g*NP+x]=ptof(w);}
  /* check: G fixes A setwise */
  for(int g=0;g<ng;g++)for(int i=0;i<na;i++){int y=perm[g*NP+A[i]],ok=0;for(int j=0;j<na;j++)if(A[j]==y)ok=1;if(!ok){fprintf(stderr,"G does not fix A\n");return 1;}}
  /* planes of H with >= 2 points of A: hyperplanes through them */
  int isaff[NP];for(int x=0;x<NP;x++)isaff[x]=pts[x][4]!=0;
  { /* enumerate planes of H as pairs (H, h) : plane = H cap h for hyperplanes h != H; collect distinct planes by point sets */
    int Hid=-1;for(int h=0;h<NP;h++){int z=1;for(int i=0;i<4;i++)if(pts[h][i])z=0;if(z)Hid=h;}
    static int seenpl[NP];ne=0;memset(seenpl,0,sizeof seenpl);
    for(int h=0;h<NP;h++){if(h==Hid||seenpl[h])continue;
      /* hyperplanes through the plane E = H cap h: h' with h' = h + c*H, i.e. same first four coordinates up to scalar */
      int hs[8],nh=0;for(int g=0;g<NP;g++){if(g==Hid)continue;int prop=1;int lam=-1;
        for(int i=0;i<4&&prop;i++){for(int l=1;l<P&&lam<0;l++){int ok=1;for(int j=0;j<4;j++)if((pts[g][j]-l*pts[h][j])%P){ok=0;break;}if(ok)lam=l;}if(lam<0)prop=0;}
        if(prop)hs[nh++]=g;}
      if(nh!=7){fprintf(stderr,"pencil %d\n",nh);return 1;}
      for(int k=0;k<7;k++)seenpl[hs[k]]=1;
      int ca=0;for(int i=0;i<na;i++){int s=0;for(int t=0;t<K;t++)s+=pts[h][t]*pts[A[i]][t];if(s%P==0)ca++;}
      if(ca<2)continue;
      if(ne>=80){fprintf(stderr,"too many planes\n");return 1;}
      for(int k=0;k<7;k++)ehp[ne][k]=hs[k];
      for(int x=0;x<NP;x++){ehk[ne][x]=0;if(!isaff[x])continue;int found=-1;
        for(int k=0;k<7;k++){int s=0;for(int t=0;t<K;t++)s+=pts[hs[k]][t]*pts[x][t];if(s%P==0)found=k;}
        if(found<0){fprintf(stderr,"partition\n");return 1;}ehk[ne][x]=found;}
      ne++;}
    printf("%d planes of H with >= 2 points of A\n",ne);}
  /* pair classes under G */
  int o=-1;{int v[K]={0,0,0,0,1};o=ptof(v);}
  int *u=malloc(sizeof(int)*NP*NP);for(long i=0;i<(long)NP*NP;i++)u[i]=(int)i;
  for(int g=0;g<ng;g++)for(int a=0;a<NP;a++)if(isaff[a])for(int b=0;b<NP;b++)if(isaff[b])uj(u,a*NP+b,perm[g*NP+a]*NP+perm[g*NP+b]);
  int Hid=-1;for(int h=0;h<NP;h++){int z=1;for(int i=0;i<4;i++)if(pts[h][i])z=0;if(z)Hid=h;}
  state s0;memset(&s0,0,sizeof s0);
  for(int e=0;e<ne;e++){for(int k=0;k<7;k++)pen[s0.npen][k]=ehp[e][k];pen[s0.npen][7]=Hid;s0.npen++;}
  for(int i=0;i<na;i++)add_point(&s0,A[i]);add_point(&s0,o);
  int first[NP],fpc[NP],nf=0;
  for(int x=0;x<NP;x++){if(!isaff[x]||x==o)continue;int pc=uf(u,o*NP+x),fd=0;for(int i=0;i<nf;i++)if(fpc[i]==pc){fd=1;break;}if(!fd){fpc[nf]=pc;first[nf]=x;nf++;}}
  printf("%d second-level classes, running %d..%d\n",nf,LO,HI<nf?HI:nf);fflush(stdout);
  t0=tlast=time(NULL);int *cand=malloc(sizeof(int)*NP);
  for(int j=LO;j<nf&&j<HI;j++){int x=first[j];long long n0[NB+1];memcpy(n0,nodes,sizeof n0);
    if(bget(&s0.blk,x)){printf("class %d (point %d): infeasible\n",j,x);fflush(stdout);continue;}
    state s=s0;add_point(&s,x);int nc=0;memset(&s.cand,0,sizeof(bs));
    for(int y=0;y<NP;y++){if(!isaff[y]||y==o||y==x||bget(&s.blk,y))continue;int pc=uf(u,o*NP+y),bad=0;for(int i=0;i<j;i++)if(fpc[i]==pc){bad=1;break;}if(!bad){cand[nc++]=y;bset(&s.cand,y);}}
    set_cand(&s);
    if(getenv("ESTIMATE")){int np2=atoi(getenv("ESTIMATE"));double sum=0,sq=0;srand(1234+j);
      for(int i=0;i<np2;i++){double e=probe(&s);sum+=e;sq+=e*e;}
      double m=sum/np2;printf("ESTIMATE class %d: %.3g nodes (std error %.2g) from %d probes\n",j,m,sqrt((sq/np2-m*m)/np2),np2);fflush(stdout);continue;}
    dfs(&s,cand,nc);
    printf("class %d (point %d): %d candidates, nodes by depth",j,x,nc);for(int d=8;d<=NT;d++)printf(" %lld",nodes[d]-n0[d]);printf(", solutions %lld, %lds\n",sols,(long)(time(NULL)-t0));fflush(stdout);}
  printf("DONE %d..%d solutions %lld %lds\n",LO,HI,sols,(long)(time(NULL)-t0));return 0;}
