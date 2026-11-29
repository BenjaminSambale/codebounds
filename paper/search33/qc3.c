/* Exhaustive search over quasi-cyclic / quasi-twisted ternary [33,18] codes of index 3 (blocks of length 11)
 * for minimum distance >= T.  Tables from qcprep.py.  Usage: qc3 TABLE PART NPARTS T
 * Code = C0 + C1 + C2 with C0 = th0 R^3 (dim 3), C1 = (th1 R) u (dim 5), C2 = (th2 R) q + (th2 R) r (dim 10),
 * u normalized (157 choices), (q,r) running through all 59293 two-dimensional subspaces in echelon form.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef struct { uint64_t h, l; } v3;
static inline v3 add(v3 a, v3 b) {
    uint64_t t = (a.l | b.h) ^ (a.h | b.l);
    v3 c; c.l = (a.h | b.h) ^ t; c.h = (a.l | b.l) ^ t; return c;
}
static inline int wt(v3 a) { return __builtin_popcountll(a.h | a.l); }

#define M 11
static int lam;
static int th[3][M], V[12][M], E2[243][M];

static void readv(FILE *f, int *v) {
    char s[64]; if (fscanf(f, "%63s", s) != 1) { fprintf(stderr, "table\n"); exit(1); }
    for (int i = 0; i < M; i++) v[i] = s[i] - '0';
}
static void shift(const int *a, int *b) {    /* b = x * a in F_3[x]/(x^11 - lam) */
    b[0] = (lam * a[M - 1]) % 3;
    for (int i = 1; i < M; i++) b[i] = a[i - 1];
}
/* row from three blocks */
static v3 mkrow(const int *a, const int *b, const int *c) {
    v3 r = {0, 0};
    const int *blk[3] = {a, b, c};
    for (int t = 0; t < 3; t++) for (int i = 0; i < M; i++) {
        int x = blk[t][i], j = t * M + i;
        if (x == 1) r.l |= 1ULL << j; else if (x == 2) r.h |= 1ULL << j;
    }
    return r;
}
static int nr;
static v3 R[18];
static void addmod(const int *a, const int *b, const int *c) {   /* rows x^j (a,b,c), j = 0..4 */
    int A[M], B[M], C[M], t[M];
    memcpy(A, a, sizeof A); memcpy(B, b, sizeof B); memcpy(C, c, sizeof C);
    for (int j = 0; j < 5; j++) {
        R[nr++] = mkrow(A, B, C);
        shift(A, t); memcpy(A, t, sizeof t); shift(B, t); memcpy(B, t, sizeof t); shift(C, t); memcpy(C, t, sizeof t);
    }
}
static int mind_ge_rows(int T, int from, int cnt) {   /* rows R[from..from+cnt-1] */
    v3 cur = {0, 0};
    long long total = 1; for (int i = 0; i < cnt; i++) total *= 3;
    for (long long i = 1; i < total; i++) {
        long long x = i; int j = 0;
        while (x % 3 == 0) { x /= 3; j++; }
        cur = add(cur, R[from + j]);
        if (wt(cur) < T) return 0;
    }
    return 1;
}
static int mind_ge(int T) {     /* 1 if all nonzero words have weight >= T */
    v3 cur = {0, 0};
    long long total = 1; for (int i = 0; i < 18; i++) total *= 3;
    for (long long i = 1; i < total; i++) {
        long long x = i; int j = 0;
        while (x % 3 == 0) { x /= 3; j++; }
        cur = add(cur, R[j]);
        if (wt(cur) < T) return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); int part = atoi(argv[2]), np = atoi(argv[3]), T = atoi(argv[4]);
    if (fscanf(f, "%d", &lam) != 1) return 1;
    for (int i = 0; i < 3; i++) readv(f, th[i]);
    for (int i = 0; i < 12; i++) readv(f, V[i]);
    for (int i = 0; i < 243; i++) readv(f, E2[i]);
    int Z[M]; memset(Z, 0, sizeof Z);
    /* normalized u */
    int U[157][3][M]; int nu = 0;
    for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) {
        memcpy(U[nu][0], th[1], sizeof Z); memcpy(U[nu][1], V[a], sizeof Z); memcpy(U[nu][2], V[b], sizeof Z); nu++;
    }
    for (int b = 0; b < 12; b++) { memcpy(U[nu][0], Z, sizeof Z); memcpy(U[nu][1], th[1], sizeof Z); memcpy(U[nu][2], V[b], sizeof Z); nu++; }
    memcpy(U[nu][0], Z, sizeof Z); memcpy(U[nu][1], Z, sizeof Z); memcpy(U[nu][2], th[1], sizeof Z); nu++;
    long long tested = 0, found = 0;
    /* filters: C2 alone (rows 0..9) and C0 + C1 (8 rows) must have minimum distance >= T */
    static char goodC2[59293]; int ngood = 0;
    for (int e = 0; e < 59293; e++) {
        nr = 0;
        if (e < 59049) { int a = e / 243, b = e % 243; addmod(th[2], Z, E2[a]); addmod(Z, th[2], E2[b]); }
        else if (e < 59292) { int a = e - 59049; addmod(th[2], E2[a], Z); addmod(Z, Z, th[2]); }
        else { addmod(Z, th[2], Z); addmod(Z, Z, th[2]); }
        goodC2[e] = mind_ge_rows(T, 0, 10); ngood += goodC2[e];
    }
    fprintf(stderr, "part %d: %d of 59293 subspaces C2 have d >= %d\n", part, ngood, T);
    for (int iu = part; iu < nu; iu += np) {
        nr = 0;
        R[nr++] = mkrow(th[0], Z, Z); R[nr++] = mkrow(Z, th[0], Z); R[nr++] = mkrow(Z, Z, th[0]);
        addmod(U[iu][0], U[iu][1], U[iu][2]);
        if (!mind_ge_rows(T, 0, 8)) { fprintf(stderr, "part %d u=%d skipped (C0+C1)\n", part, iu); continue; }
        for (int e = 0; e < 59293; e++) {
            if (!goodC2[e]) continue;
            nr = 0;
            R[nr++] = mkrow(th[0], Z, Z); R[nr++] = mkrow(Z, th[0], Z); R[nr++] = mkrow(Z, Z, th[0]);
            addmod(U[iu][0], U[iu][1], U[iu][2]);
            if (e < 59049) {
                int a = e / 243, b = e % 243;
                addmod(th[2], Z, E2[a]); addmod(Z, th[2], E2[b]);
            } else if (e < 59292) {
                int a = e - 59049;
                addmod(th[2], E2[a], Z); addmod(Z, Z, th[2]);
            } else {
                addmod(Z, th[2], Z); addmod(Z, Z, th[2]);
            }
            tested++;
            if (mind_ge(T)) {
                found++;
                printf("FOUND lam=%d u=%d e=%d\n", lam, iu, e);
                for (int i = 0; i < 18; i++) {
                    for (int j = 0; j < 33; j++) putchar((R[i].l >> j & 1) ? '1' : (R[i].h >> j & 1) ? '2' : '0');
                    putchar('\n');
                }
                fflush(stdout);
            }
        }
        fprintf(stderr, "part %d u=%d tested=%lld found=%lld\n", part, iu, tested, found);
    }
    printf("DONE part %d tested %lld found %lld\n", part, tested, found);
    return 0;
}
