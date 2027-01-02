/* Brouwer-Zimmermann lower bound on the minimum distance of a binary linear code, n, k <= 128.

   Usage: mindist FILE D
   FILE: rows of a generator matrix as strings of 0 and 1 (blank lines and lines starting with # are ignored).
   Shows that every nonzero codeword has weight >= D, or prints a codeword of weight < D.

   Disjoint information sets I_1, I_2, ... are chosen greedily; Gamma_j is a generator matrix that is systematic on
   the r_j = |I_j| columns of I_j, and its other k - r_j rows vanish on I_j. A codeword c = u Gamma_j that is not
   among the sums of at most w rows of Gamma_j has wt(u) >= w + 1, hence at least w + 1 - (k - r_j) ones in I_j.
   After all sums of w rows of Gamma_1..Gamma_j and of w - 1 rows of the other matrices have been examined, every
   codeword not seen has weight >= sum_i max(0, w_i + 1 - (k - r_i)).
   Compile: gcc -O3 -march=native -fopenmp -o mindist mindist.c */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned __int128 u128;
static int n, k, m;
static u128 G[128], Gam[130][128];
static int rk[130];

static inline int wt(u128 x) { return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64)); }
static inline int bit(u128 x, int c) { return (int)((x >> c) & 1); }

static void print_word(u128 x) {
    for (int c = 0; c < n; c++) putchar(bit(x, c) ? '1' : '0');
    putchar('\n');
}

/* minimum weight of the sums of exactly w rows of R; *arg receives such a sum of that weight */
static int level(const u128 *R, int w, u128 *arg) {
    int best = 1 << 20; u128 bestw = 0;
    #pragma omp parallel
    {
        int lbest = 1 << 20; u128 lw = 0;
        #pragma omp for schedule(dynamic, 1)
        for (int first = 0; first <= k - w; first++) {
            int p[130]; u128 acc[130];
            p[1] = first; acc[1] = R[first];
            if (w == 1) { int c = wt(acc[1]); if (c < lbest) { lbest = c; lw = acc[1]; } continue; }
            int t = 2; p[2] = first;
            while (t >= 2) {
                p[t]++;
                if (p[t] > k - 1 - (w - t)) { t--; continue; }
                acc[t] = acc[t - 1] ^ R[p[t]];
                if (t == w) { int c = wt(acc[t]); if (c < lbest) { lbest = c; lw = acc[t]; } }
                else { t++; p[t] = p[t - 1]; }
            }
        }
        #pragma omp critical
        { if (lbest < best) { best = lbest; bestw = lw; } }
    }
    *arg = bestw;
    return best;
}

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: mindist FILE D\n"); return 2; }
    int D = atoi(argv[2]);
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    char line[1024]; k = 0; n = -1;
    while (fgets(line, sizeof line, f)) {
        int len = (int)strcspn(line, "\r\n");
        if (len == 0 || line[0] == '#') continue;
        if (n < 0) n = len;
        if (len != n || n > 128 || k >= 128) { fprintf(stderr, "bad row %d\n", k + 1); return 2; }
        u128 r = 0;
        for (int c = 0; c < n; c++) {
            if (line[c] == '1') r |= (u128)1 << c;
            else if (line[c] != '0') { fprintf(stderr, "bad character in row %d\n", k + 1); return 2; }
        }
        G[k++] = r;
    }
    fclose(f);
    /* rank check */
    { u128 M[128]; memcpy(M, G, sizeof(u128) * k); int r = 0;
      for (int c = 0; c < n && r < k; c++) {
          int piv = -1; for (int i = r; i < k; i++) if (bit(M[i], c)) { piv = i; break; }
          if (piv < 0) continue;
          u128 t = M[r]; M[r] = M[piv]; M[piv] = t;
          for (int i = 0; i < k; i++) if (i != r && bit(M[i], c)) M[i] ^= M[r];
          r++;
      }
      if (r != k) { fprintf(stderr, "rows are linearly dependent (rank %d of %d)\n", r, k); return 2; } }
    /* disjoint information sets */
    int used[128] = {0};
    m = 0;
    for (;;) {
        u128 M[128]; memcpy(M, G, sizeof(u128) * k); int r = 0;
        for (int c = 0; c < n && r < k; c++) {
            if (used[c]) continue;
            int piv = -1; for (int i = r; i < k; i++) if (bit(M[i], c)) { piv = i; break; }
            if (piv < 0) continue;
            u128 t = M[r]; M[r] = M[piv]; M[piv] = t;
            for (int i = 0; i < k; i++) if (i != r && bit(M[i], c)) M[i] ^= M[r];
            used[c] = 1; r++;
        }
        if (r == 0) break;
        memcpy(Gam[m], M, sizeof(u128) * k); rk[m] = r; m++;
    }
    printf("[%d,%d] code, %d information sets with ranks", n, k, m);
    for (int j = 0; j < m; j++) printf(" %d", rk[j]);
    printf("; target d >= %d\n", D);
    fflush(stdout);
    int minfound = 1 << 20; u128 minword = 0;
    for (int w = 1; w <= k; w++) {
        for (int j = 0; j < m; j++) {
            u128 x; int b = level(Gam[j], w, &x);
            if (b < minfound) { minfound = b; minword = x; }
            int L = 0;
            for (int i = 0; i < m; i++) { int c = (i <= j ? w + 1 : w) - (k - rk[i]); if (c > 0) L += c; }
            printf("w=%d matrix %d: lower bound %d, lightest word found %d\n", w, j + 1, L, minfound);
            fflush(stdout);
            if (minfound < D) { printf("RESULT: codeword of weight %d < %d:\n", minfound, D); print_word(minword); return 1; }
            if (L >= D) { printf("RESULT: minimum distance >= %d (lightest word found: %d)\n", D, minfound); return 0; }
        }
    }
    printf("RESULT: minimum distance = %d\n", minfound);
    return 0;
}
