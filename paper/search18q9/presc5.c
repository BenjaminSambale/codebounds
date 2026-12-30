/* Search for N points of PG(K-1,q), q in {2,3,4,5,7,8,9}, K <= 6, any R of them linearly independent (parity check
   matrices of [N, N-K, R+1]_q codes), invariant under a given matrix g in GL(K,q) (entries 0..q-1 in the encoding
   of the field elements of src/codes.py).  Compile: gcc -O2 -o presc5 presc5.c
   Example (the [18,12,6]_9 code): ./presc5 9 6 5 18 $(awk '$1=="2_2"{$1="";print}' mats9.txt) 1  The set is a union of <g>-orbits.
   Symmetry: S contains the representative of the first class (under random invertible elements of the centralizer
   of g) of <g>-orbits meeting S and no orbit of an earlier class.
   blk = points in the span of at most R-1 chosen points; an orbit is added point by point (each point outside blk).
   Candidate orbits are filtered by "all points outside blk"; bound: sizes of the candidate orbits, with fixed points
   of an eigenspace of dimension f <= R-1 counted at most f times.
   Usage: presc5 q K R N g11 ... gKK [MAXSOL] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define MAXK 6
#define MAXP 128
static int q, K, R, N, NP, NV, W;
static int FA[9][9], FM[9][9], FNEG[9], INV[9];
static int (*pt)[MAXK], *idx;
static int ncoef[MAXK + 1], *coef[MAXK + 1];
static int G[MAXK][MAXK];
typedef uint64_t word;
static void field(void) {
    int pc, e, cs[3] = {0, 0, 0};
    switch (q) {
    case 2: case 3: case 5: case 7: pc = q; e = 1; break;
    case 4: pc = 2; e = 2; cs[0] = 1; cs[1] = 1; break;
    case 8: pc = 2; e = 3; cs[0] = 1; cs[1] = 1; cs[2] = 0; break;
    case 9: pc = 3; e = 2; cs[0] = 1; cs[1] = 0; break;
    default: fprintf(stderr, "q\n"); exit(1);
    }
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        int x[3], y[3], s = 0, m = 1;
        for (int i = 0, t = a, u = b; i < e; i++, t /= pc, u /= pc) { x[i] = t % pc; y[i] = u % pc; }
        for (int i = 0; i < e; i++) { s += ((x[i] + y[i]) % pc) * m; m *= pc; }
        FA[a][b] = s;
        int r[5] = {0, 0, 0, 0, 0};
        for (int i = 0; i < e; i++) for (int j = 0; j < e; j++) r[i + j] = (r[i + j] + x[i] * y[j]) % pc;
        for (int d = 2 * e - 2; d >= e; d--) { int c = r[d]; r[d] = 0; for (int i = 0; i < e; i++) r[d - e + i] = ((r[d - e + i] - c * cs[i]) % pc + pc) % pc; }
        s = 0; m = 1; for (int i = 0; i < e; i++) { s += r[i] * m; m *= pc; }
        FM[a][b] = s;
    }
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) if (FA[a][b] == 0) FNEG[a] = b;
    for (int a = 1; a < q; a++) for (int b = 1; b < q; b++) if (FM[a][b] == 1) INV[a] = b;
}
static int enc(const int *v) { int s = 0; for (int i = K - 1; i >= 0; i--) s = s * q + v[i]; return s; }
static int normidx(const int *v) {
    int f = 0; for (int i = 0; i < K; i++) if (v[i]) { f = v[i]; break; }
    if (!f) return -1;
    int w[MAXK]; for (int i = 0; i < K; i++) w[i] = FM[v[i]][INV[f]]; return idx[enc(w)];
}
static void apply(int M[MAXK][MAXK], const int *v, int *w) {
    for (int i = 0; i < K; i++) { int s = 0; for (int j = 0; j < K; j++) s = FA[s][FM[M[i][j]][v[j]]]; w[i] = s; }
}
static inline void bset(word *b, int x) { b[x >> 6] |= 1ULL << (x & 63); }
static inline int bget(const word *b, int x) { return (b[x >> 6] >> (x & 63)) & 1; }
static void span_into(word *b, const int *p, int m) {
    int v[MAXK];
    for (int c = 0; c < ncoef[m]; c++) {
        const int *cf = coef[m] + c * m;
        for (int i = 0; i < K; i++) { int s = 0; for (int j = 0; j < m; j++) s = FA[s][FM[cf[j]][pt[p[j]][i]]]; v[i] = s; }
        int y = normidx(v); if (y >= 0) bset(b, y);
    }
}
typedef struct { word *blk; int T[64], nt, nfix[9]; } state;
/* add point x: mark the spans of x with all subsets of T of size <= R-2 */
static void add_point(state *s, int x) {
    int p[MAXK]; p[0] = x; span_into(s->blk, p, 1);
    int n = s->nt; const int *T = s->T;
    for (int a = 0; a < n; a++) { p[1] = T[a]; if (R >= 3) span_into(s->blk, p, 2);
        if (R >= 4) for (int b = a + 1; b < n; b++) { p[2] = T[b]; span_into(s->blk, p, 3);
            if (R >= 5) for (int c = b + 1; c < n; c++) { p[3] = T[c]; span_into(s->blk, p, 4);
                if (R >= 6) for (int d = c + 1; d < n; d++) { p[4] = T[d]; span_into(s->blk, p, 5); } } } }
    s->T[s->nt++] = x;
}
static int norb, *osz, (*opt)[MAXP], *ofix, *valid; static int cap[9];
static int add_orbit(state *s, int o) {
    for (int k = 0; k < osz[o]; k++) { int x = opt[o][k]; if (bget(s->blk, x)) return 0; add_point(s, x); }
    if (ofix[o] >= 0) s->nfix[ofix[o]]++;
    return 1;
}
static int feasible(const state *s, int o) {
    for (int k = 0; k < osz[o]; k++) if (bget(s->blk, opt[o][k])) return 0;
    if (ofix[o] >= 0 && s->nfix[ofix[o]] >= cap[ofix[o]]) return 0;
    return 1;
}
static long long nodes = 0, sols = 0, maxsol = 0; static time_t t0, tlast; static int pbig = 1;
static int bound_ok(const state *s, const int *cand, int nc) {
    int need = N - s->nt, big = 0, fx[9] = {0};
    for (int i = 0; i < nc; i++) { int o = cand[i]; if (osz[o] > 1) big += osz[o]; else fx[ofix[o]]++; }
    int b = 0; for (int e = 1; e < q; e++) { int c = cap[e] - s->nfix[e]; b += fx[e] < c ? fx[e] : c; }
    return big + b >= need;
}
static void report(const state *s) {
    sols++; printf("SOLUTION");
    for (int i = 0; i < s->nt; i++) { printf(" "); for (int t = 0; t < K; t++) printf("%d", pt[s->T[i]][t]); }
    printf("\n"); fflush(stdout);
    if (maxsol && sols >= maxsol) { printf("STOP\n"); exit(0); }
}
static void dfs(const state *s, const int *cand, int nc) {
    nodes++;
    if (time(NULL) - tlast >= 600) { tlast = time(NULL); printf("  progress %lld nodes, depth %d, %lds\n", nodes, s->nt, (long)(tlast - t0)); fflush(stdout); }
    if (s->nt == N) { report(s); return; }
    if (!bound_ok(s, cand, nc)) return;
    int *c2 = malloc(sizeof(int) * (nc + 1)); state ns; ns.blk = malloc(sizeof(word) * W);
    for (int c = 0; c < nc; c++) {
        int o = cand[c]; if (osz[o] > N - s->nt) continue;
        memcpy(ns.blk, s->blk, sizeof(word) * W); memcpy(ns.T, s->T, sizeof(int) * s->nt); ns.nt = s->nt; memcpy(ns.nfix, s->nfix, sizeof ns.nfix);
        if (!add_orbit(&ns, o)) continue;
        int k = 0; for (int d = c + 1; d < nc; d++) { int r = cand[d]; if (osz[r] <= N - ns.nt && feasible(&ns, r)) c2[k++] = r; }
        dfs(&ns, c2, k);
    }
    free(ns.blk); free(c2);
}
static int uf(int *u, int x) { while (u[x] != x) { u[x] = u[u[x]]; x = u[x]; } return x; }
static void uj(int *u, int a, int b) { a = uf(u, a); b = uf(u, b); if (a != b) { if (a < b) u[b] = a; else u[a] = b; } }
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: presc5 q K R N g11..gKK [MAXSOL]\n"); return 1; }
    q = atoi(argv[1]); K = atoi(argv[2]); R = atoi(argv[3]); N = atoi(argv[4]);
    if (argc < 5 + K * K) { fprintf(stderr, "matrix\n"); return 1; }
    for (int i = 0; i < K * K; i++) G[i / K][i % K] = atoi(argv[5 + i]);
    if (argc > 5 + K * K) maxsol = atoll(argv[5 + K * K]);
    field(); srand(12345);
    NV = 1; for (int i = 0; i < K; i++) NV *= q;
    NP = (NV - 1) / (q - 1); W = (NP + 63) / 64;
    pt = malloc(sizeof(int[MAXK]) * NP); idx = malloc(sizeof(int) * NV);
    int np = 0;
    for (int e = 1; e < NV; e++) {
        int v[MAXK], t = e; for (int i = 0; i < K; i++) { v[i] = t % q; t /= q; }
        int f = 0; for (int i = 0; i < K; i++) if (v[i]) { f = v[i]; break; }
        if (f == 1) { for (int i = 0; i < K; i++) pt[np][i] = v[i]; idx[e] = np++; } else idx[e] = -1;
    }
    for (int m = 1; m <= R && m <= MAXK; m++) {
        int tot = 1; for (int i = 0; i < m; i++) tot *= q;
        coef[m] = malloc(sizeof(int) * m * tot); ncoef[m] = 0;
        for (int e = 1; e < tot; e++) {
            int v[MAXK], t = e; for (int i = 0; i < m; i++) { v[i] = t % q; t /= q; }
            int f = 0; for (int i = 0; i < m; i++) if (v[i]) { f = v[i]; break; }
            if (f == 1) { memcpy(coef[m] + ncoef[m] * m, v, sizeof(int) * m); ncoef[m]++; }
        }
    }
    /* orbits, non-fixed first */
    int *seen = calloc(NP, sizeof(int)), *orbof = malloc(sizeof(int) * NP);
    int ntmp = 0, (*tmp)[MAXP] = malloc(sizeof(int[MAXP]) * NP), *tsz = malloc(sizeof(int) * NP);
    for (int x = 0; x < NP; x++) {
        if (seen[x]) continue; int y = x, w[MAXK]; tsz[ntmp] = 0;
        do { if (tsz[ntmp] >= MAXP) { fprintf(stderr, "orbit longer than %d\n", MAXP); return 1; } tmp[ntmp][tsz[ntmp]++] = y; seen[y] = 1; apply(G, pt[y], w); y = normidx(w); } while (y != x);
        ntmp++;
    }
    osz = malloc(sizeof(int) * ntmp); opt = malloc(sizeof(int[MAXP]) * ntmp); ofix = malloc(sizeof(int) * ntmp); valid = malloc(sizeof(int) * ntmp);
    norb = 0;
    for (int pass = 0; pass < 2; pass++) for (int i = 0; i < ntmp; i++) {
        if ((tsz[i] == 1) != (pass == 1)) continue;
        if (tsz[i] > 1) { if (pbig > 1 && tsz[i] != pbig) { fprintf(stderr, "orbit lengths %d and %d\n", pbig, tsz[i]); return 1; } pbig = tsz[i]; }
        osz[norb] = tsz[i]; for (int k = 0; k < tsz[i]; k++) { opt[norb][k] = tmp[i][k]; orbof[tmp[i][k]] = norb; } norb++;
    }
    /* fixed points: eigenvalue and caps */
    int cntf[9] = {0};
    for (int o = 0; o < norb; o++) {
        ofix[o] = -1;
        if (osz[o] == 1) { int x = opt[o][0], w[MAXK]; apply(G, pt[x], w); for (int i = 0; i < K; i++) if (pt[x][i]) { ofix[o] = FM[w[i]][INV[pt[x][i]]]; break; } cntf[ofix[o]]++; }
    }
    for (int e = 1; e < q; e++) { int c = cntf[e], d = 0, pw = 1, s = 0; while (s < c) { s += pw; pw *= q; d++; } cap[e] = (c == 0) ? 0 : (d <= R - 1 ? d : N); }
    /* valid orbits: their points satisfy the condition */
    int nvalid = 0;
    { state t; t.blk = malloc(sizeof(word) * W);
      for (int o = 0; o < norb; o++) { memset(t.blk, 0, sizeof(word) * W); t.nt = 0; memset(t.nfix, 0, sizeof t.nfix);
          valid[o] = osz[o] <= N && add_orbit(&t, o); nvalid += valid[o]; }
      free(t.blk); }
    /* centralizer: solve XG = GX over F_q */
    int ngen = 0; static int gens[32][MAXK][MAXK];
    {
        int nvar = K * K, A[MAXK * MAXK][MAXK * MAXK]; memset(A, 0, sizeof A);
        for (int i = 0; i < K; i++) for (int j = 0; j < K; j++) { int r = i * K + j;
            for (int k = 0; k < K; k++) { A[r][i * K + k] = FA[A[r][i * K + k]][G[k][j]]; A[r][k * K + j] = FA[A[r][k * K + j]][FNEG[G[i][k]]]; } }
        int piv[MAXK * MAXK], isp[MAXK * MAXK], npv = 0; memset(isp, 0, sizeof isp);
        for (int c = 0; c < nvar && npv < nvar; c++) {
            int p = -1; for (int r = npv; r < nvar; r++) if (A[r][c]) { p = r; break; } if (p < 0) continue;
            for (int t = 0; t < nvar; t++) { int z = A[p][t]; A[p][t] = A[npv][t]; A[npv][t] = z; }
            int iv = INV[A[npv][c]]; for (int t = 0; t < nvar; t++) A[npv][t] = FM[A[npv][t]][iv];
            for (int r = 0; r < nvar; r++) if (r != npv && A[r][c]) { int f = A[r][c]; for (int t = 0; t < nvar; t++) A[r][t] = FA[A[r][t]][FNEG[FM[f][A[npv][t]]]]; }
            piv[npv++] = c; isp[c] = 1;
        }
        int nb = 0; static int basis[MAXK * MAXK][MAXK * MAXK];
        for (int fc = 0; fc < nvar; fc++) { if (isp[fc]) continue; int x[MAXK * MAXK]; memset(x, 0, sizeof x); x[fc] = 1;
            for (int r = 0; r < npv; r++) x[piv[r]] = FNEG[A[r][fc]]; memcpy(basis[nb++], x, sizeof x); }
        for (int tries = 0; ngen < 24 && tries < 100000; tries++) {
            int X[MAXK][MAXK]; memset(X, 0, sizeof X);
            for (int b = 0; b < nb; b++) { int c = rand() % q; for (int t = 0; t < nvar; t++) X[t / K][t % K] = FA[X[t / K][t % K]][FM[c][basis[b][t]]]; }
            int M[MAXK][MAXK]; memcpy(M, X, sizeof M); int ok = 1;
            for (int c = 0; c < K && ok; c++) { int p = -1; for (int r = c; r < K; r++) if (M[r][c]) { p = r; break; } if (p < 0) { ok = 0; break; }
                if (p != c) for (int t = 0; t < K; t++) { int z = M[p][t]; M[p][t] = M[c][t]; M[c][t] = z; }
                int iv = INV[M[c][c]]; for (int r = c + 1; r < K; r++) if (M[r][c]) { int f = FM[M[r][c]][iv]; for (int t = 0; t < K; t++) M[r][t] = FA[M[r][t]][FNEG[FM[f][M[c][t]]]]; } }
            if (!ok) continue;
            for (int i = 0; i < K; i++) for (int j = 0; j < K; j++) { int a = 0, b = 0; for (int k = 0; k < K; k++) { a = FA[a][FM[X[i][k]][G[k][j]]]; b = FA[b][FM[G[i][k]][X[k][j]]]; } if (a != b) { fprintf(stderr, "centralizer\n"); return 1; } }
            memcpy(gens[ngen++], X, sizeof X);
        }
        printf("centralizer algebra dimension %d, %d generators\n", nb, ngen);
    }
    int *u = malloc(sizeof(int) * norb); for (int o = 0; o < norb; o++) u[o] = o;
    for (int h = 0; h < ngen; h++) for (int o = 0; o < norb; o++) { int w[MAXK]; apply(gens[h], pt[opt[o][0]], w); uj(u, o, orbof[normidx(w)]); }
    int ncl = 0; for (int o = 0; o < norb; o++) if (valid[o] && uf(u, o) == o) ncl++;
    printf("q = %d, K = %d, R = %d, N = %d: %d points, %d orbits (length %d), %d valid, %d classes; caps", q, K, R, N, NP, norb, pbig, nvalid, ncl);
    for (int e = 1; e < q; e++) if (cap[e]) printf(" %d:%d", e, cap[e]); printf("\n"); fflush(stdout);
    t0 = tlast = time(NULL);
    int *cand = malloc(sizeof(int) * norb);
    for (int r = 0; r < norb; r++) {
        if (!valid[r] || uf(u, r) != r) continue;
        state s; s.blk = calloc(W, sizeof(word)); s.nt = 0; memset(s.nfix, 0, sizeof s.nfix);
        add_orbit(&s, r); long long n0 = nodes, s0 = sols; int nc = 0;
        for (int o = 0; o < norb; o++) if (valid[o] && o != r && uf(u, o) >= r && osz[o] <= N - s.nt && feasible(&s, o)) cand[nc++] = o;
        dfs(&s, cand, nc);
        printf("root %d (size %d): nodes %lld, solutions %lld, %lds\n", r, osz[r], nodes - n0, sols - s0, (long)(time(NULL) - t0)); fflush(stdout);
        free(s.blk);
    }
    printf("DONE N %d complete, solutions %lld, nodes %lld, %lds\n", N, sols, nodes, (long)(time(NULL) - t0));
    return 0;
}
