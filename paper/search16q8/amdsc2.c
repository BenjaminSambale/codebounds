/* C version of the search in amds.py, over an arbitrary field F_q given by its addition and multiplication tables
   (optional section FIELD at the end of the input file, written by amdsq.py; without it q is a prime).
   Based on amdsc.c.  Input file (written by EXPORT=file python3 amds.py CASE 0 0):
     p r t DT
     nreps reps...
     nV V...            (syndromes with cw >= DT-2, ascending)
     cw[0..N-1]
   Syndromes are integers in base p (r digits).  Usage: amdsc FILE LO HI  (orbit representatives LO..HI-1).
   Same search as amds.py: s_2 = representative, s_3 < ... < s_t; when s_v is added, every candidate s_t is
   checked against all z with z_v != 0, z_t != 0 and arbitrary coefficients on the earlier syndromes.
   Since cw, wt and [sum != 0] are invariant under scaling z, the coefficient of s_v is normalized to 1. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int p, r, t, DT, N, MAXW, NL, NH;
static unsigned char *cw;
static unsigned *addL, *addH, *mulT;
static int *fadd, *fmul;   /* field tables, q x q */
static int *reps, nreps, *V, nV;
static long long nodes[64];
static long long sols = 0, maxsol = 0;
static time_t T0;

static inline unsigned add(unsigned x, unsigned y) {
    return addH[(x / NL) * NH + y / NL] * NL + addL[(x % NL) * NL + y % NL];
}

typedef struct { unsigned syn; int wt, sm; } Z;

/* all z on S with wt(z) <= MAXW, sorted by weight */
static Z *combos(int *S, int ns, int *nz) {
    int cap = 1; Z *cur = malloc(sizeof(Z)); cur[0].syn = 0; cur[0].wt = 0; cur[0].sm = 0; int n = 1;
    for (int i = 0; i < ns; i++) {
        int m = 0;
        for (int j = 0; j < n; j++) if (cur[j].wt < MAXW) m++;
        Z *nx = malloc(sizeof(Z) * (n + (size_t)m * (p - 1))); int k = 0;
        for (int j = 0; j < n; j++) nx[k++] = cur[j];
        for (int j = 0; j < n; j++) if (cur[j].wt < MAXW)
            for (int a = 1; a < p; a++) {
                nx[k].syn = add(cur[j].syn, mulT[a * N + S[i]]); nx[k].wt = cur[j].wt + 1; nx[k].sm = fadd[cur[j].sm * p + a]; k++;
            }
        free(cur); cur = nx; n = k; (void)cap;
    }
    /* sort by weight (counting sort) */
    Z *out = malloc(sizeof(Z) * n); int k = 0;
    for (int w = 0; w <= MAXW; w++) for (int j = 0; j < n; j++) if (cur[j].wt == w) out[k++] = cur[j];
    free(cur); *nz = n; return out;
}

/* keep t in T[0..nt) compatible with v given S */
static int filt(int *S, int ns, int v, int *T, int nt, int *out) {
    int nz; Z *zs = combos(S, ns, &nz);
    /* bases z + v and thresholds per a */
    unsigned *base = malloc(sizeof(unsigned) * nz); signed char *thr = malloc((size_t)nz * p); int nb = 0;
    for (int j = 0; j < nz; j++) {
        int any = 0; unsigned b = add(zs[j].syn, (unsigned)v); int bw = zs[j].wt + 1, bs = fadd[zs[j].sm * p + 1];
        for (int a = 1; a < p; a++) {
            int th = DT - (bw + 1) - (fadd[bs * p + a] != 0);
            thr[nb * p + a] = th; if (th > 0) any = 1;
        }
        if (any) base[nb++] = b;
    }
    int k = 0;
    for (int i = 0; i < nt; i++) {
        int tt = T[i], ok = 1;
        for (int j = 0; j < nb && ok; j++)
            for (int a = 1; a < p; a++) {
                int th = thr[j * p + a];
                if (th > 0 && cw[add(base[j], mulT[a * N + tt])] < th) { ok = 0; break; }
            }
        if (ok) out[k++] = tt;
    }
    free(zs); free(base); free(thr); return k;
}

static void rec(int *S, int ns, int *cand, int nc) {
    nodes[ns]++;
    if (ns == t - 1) {
        sols++; printf("SOLUTION");
        for (int i = 0; i < ns; i++) printf(" %d", S[i]);
        printf("\n"); fflush(stdout);
        if (maxsol && sols >= maxsol) { printf("stop after MAXSOL solutions\n"); exit(0); }
        return;
    }
    int *nxt = malloc(sizeof(int) * (nc + 1));
    for (int i = 0; i < nc; i++) {
        if (ns == 1 && i % 50 == 0) {
            printf("  s3 %d/%d nodes [", i, nc);
            for (int d = 0; d <= t; d++) printf(d ? ", %lld" : "%lld", nodes[d]);
            printf("] %lds\n", (long)(time(NULL) - T0)); fflush(stdout);
        }
        int nrest = nc - i - 1;
        if (nrest < t - 2 - ns) break;
        S[ns] = cand[i];
        if (ns + 1 < t - 1) { int k = filt(S, ns, cand[i], cand + i + 1, nrest, nxt); rec(S, ns + 1, nxt, k); }
        else rec(S, ns + 1, cand + i + 1, nrest);
    }
    free(nxt);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: amdsc FILE LO HI\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); if (!f) { perror(argv[1]); return 1; }
    if (fscanf(f, "%d %d %d %d", &p, &r, &t, &DT) != 4) return 1;
    N = 1; for (int i = 0; i < r; i++) N *= p;
    int rl = (r + 1) / 2; NL = 1; for (int i = 0; i < rl; i++) NL *= p; NH = N / NL;
    if (fscanf(f, "%d", &nreps) != 1) return 1;
    reps = malloc(sizeof(int) * nreps);
    for (int i = 0; i < nreps; i++) if (fscanf(f, "%d", &reps[i]) != 1) return 1;
    if (fscanf(f, "%d", &nV) != 1) return 1;
    V = malloc(sizeof(int) * nV);
    for (int i = 0; i < nV; i++) if (fscanf(f, "%d", &V[i]) != 1) return 1;
    cw = malloc(N);
    for (int i = 0; i < N; i++) { int c; if (fscanf(f, "%d", &c) != 1) return 1; cw[i] = (unsigned char)c; }
    fadd = malloc(sizeof(int) * p * p); fmul = malloc(sizeof(int) * p * p);
    char word[16];
    if (fscanf(f, "%15s", word) == 1 && !strcmp(word, "FIELD")) {
        for (int i = 0; i < p * p; i++) if (fscanf(f, "%d", &fadd[i]) != 1) return 1;
        for (int i = 0; i < p * p; i++) if (fscanf(f, "%d", &fmul[i]) != 1) return 1;
    } else {
        for (int a = 0; a < p; a++) for (int b = 0; b < p; b++) { fadd[a * p + b] = (a + b) % p; fmul[a * p + b] = a * b % p; }
    }
    fclose(f);
    MAXW = DT - 3;
    if (getenv("MAXSOL")) maxsol = atoll(getenv("MAXSOL"));
    /* digitwise addition tables for the low rl digits and the high r-rl digits, and multiplication */
    addL = malloc(sizeof(unsigned) * NL * NL); addH = malloc(sizeof(unsigned) * NH * NH);
    for (int x = 0; x < NL; x++) for (int y = 0; y < NL; y++) {
        unsigned s = 0, m = 1; int a = x, b = y;
        for (int i = 0; i < rl; i++) { s += fadd[(a % p) * p + b % p] * m; m *= p; a /= p; b /= p; }
        addL[x * NL + y] = s;
    }
    for (int x = 0; x < NH; x++) for (int y = 0; y < NH; y++) {
        unsigned s = 0, m = 1; int a = x, b = y;
        for (int i = 0; i < r - rl; i++) { s += fadd[(a % p) * p + b % p] * m; m *= p; a /= p; b /= p; }
        addH[x * NH + y] = s;
    }
    mulT = malloc(sizeof(unsigned) * (size_t)p * N);
    for (int a = 0; a < p; a++) for (int x = 0; x < N; x++) {
        unsigned s = 0, m = 1; int b = x;
        for (int i = 0; i < r; i++) { s += fmul[a * p + b % p] * m; m *= p; b /= p; }
        mulT[a * N + x] = s;
    }
    int lo = atoi(argv[2]), hi = atoi(argv[3]); if (hi > nreps) hi = nreps;
    int *S = malloc(sizeof(int) * (t + 1)), *T = malloc(sizeof(int) * nV), *c = malloc(sizeof(int) * nV);
    for (int rr = lo; rr < hi; rr++) {
        time_t t0 = time(NULL); T0 = t0; int s2 = reps[rr], nt = 0;
        for (int i = 0; i < nV; i++) if (V[i] != s2) T[nt++] = V[i];
        S[0] = s2;
        int nc = filt(S, 0, s2, T, nt, c);
        long long before = sols;
        rec(S, 1, c, nc);
        printf("rep %d: s2=%d, %d candidates for s3, solutions %lld, nodes per depth [", rr, s2, nc, sols - before);
        for (int d = 0; d <= t; d++) printf(d ? ", %lld" : "%lld", nodes[d]);
        printf("], %lds\n", (long)(time(NULL) - t0)); fflush(stdout);
    }
    printf("total solutions %lld\n", sols);
    return 0;
}
