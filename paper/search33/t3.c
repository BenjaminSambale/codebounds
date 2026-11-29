/* Tools for ternary linear codes (n <= 64).
 *
 *   t3 mind T          : read codes from stdin ("n k" then k rows of n digits 0..2, repeated until EOF);
 *                        for each print "ok" if the minimum distance is >= T, else "fail w" with a word
 *                        weight w < T found (early exit).
 *   t3 dist            : read one code, print its minimum distance and weight distribution.
 *   t3 coset           : read one code, print the number of cosets for each coset leader weight
 *                        (breadth first search over the 3^(n-k) syndromes, n-k <= 20).
 *
 * Vectors are bit sliced: bit i of (h,l) encodes coordinate i as 0=(0,0), 1=(0,1), 2=(1,0).
 * The words of the code are enumerated in modular Gray code order: in step i the generator row v_3(i) is
 * added, so every step costs one addition.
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
static inline v3 neg(v3 a) { v3 c; c.h = a.l; c.l = a.h; return c; }
static inline int wt(v3 a) { return __builtin_popcountll(a.h | a.l); }

static int n, k;
static int M[64][64];

static int readcode(void) {
    if (scanf("%d %d", &n, &k) != 2) return 0;
    for (int i = 0; i < k; i++) for (int j = 0; j < n; j++) {
        int c; do { c = getchar(); } while (c != EOF && (c < '0' || c > '2'));
        if (c == EOF) { fprintf(stderr, "unexpected EOF\n"); exit(1); }
        M[i][j] = c - '0';
    }
    return 1;
}

static v3 row(int i) {
    v3 r = {0, 0};
    for (int j = 0; j < n; j++) {
        if (M[i][j] == 1) r.l |= 1ULL << j;
        else if (M[i][j] == 2) r.h |= 1ULL << j;
    }
    return r;
}

/* minimum weight of the code if it is < T (returns weight), else returns T; counts distribution if cnt */
static int scan(int T, long long *cnt) {
    v3 R[64], RN[64];
    for (int i = 0; i < k; i++) { R[i] = row(i); RN[i] = neg(R[i]); }
    int dig[64]; memset(dig, 0, sizeof dig);
    v3 cur = {0, 0};
    long long total = 1; for (int i = 0; i < k; i++) total *= 3;
    int best = n + 1;
    for (long long i = 1; i < total; i++) {
        long long x = i; int j = 0;
        while (x % 3 == 0) { x /= 3; j++; }
        cur = add(cur, R[j]);          /* digit j of the Gray code word increases by 1 */
        (void)RN;
        int w = wt(cur);
        if (cnt) cnt[w]++;
        if (w < best) { best = w; if (!cnt && best < T) return best; }
    }
    return best;
}

/* Gaussian elimination to systematic form G = [I | P] up to a column permutation perm */
static int systematic(int perm[]) {
    int piv[64], ispiv[64]; memset(ispiv, 0, sizeof ispiv);
    int r = 0;
    for (int c = 0; c < n && r < k; c++) {
        int p = -1;
        for (int i = r; i < k; i++) if (M[i][c]) { p = i; break; }
        if (p < 0) continue;
        for (int j = 0; j < n; j++) { int t = M[r][j]; M[r][j] = M[p][j]; M[p][j] = t; }
        int inv = M[r][c] == 1 ? 1 : 2;
        for (int j = 0; j < n; j++) M[r][j] = (M[r][j] * inv) % 3;
        for (int i = 0; i < k; i++) if (i != r && M[i][c]) {
            int f = M[i][c];
            for (int j = 0; j < n; j++) M[i][j] = ((M[i][j] - f * M[r][j]) % 3 + 3) % 3;
        }
        piv[r] = c; ispiv[c] = 1; r++;
    }
    /* column order: pivot columns first, then the others */
    int m = 0;
    for (int i = 0; i < r; i++) perm[m++] = piv[i];
    for (int j = 0; j < n; j++) if (!ispiv[j]) perm[m++] = j;
    static int N2[64][64];
    for (int i = 0; i < k; i++) for (int j = 0; j < n; j++) N2[i][j] = M[i][perm[j]];
    memcpy(M, N2, sizeof N2);
    return r;
}

static void cosets(void) {
    int perm[64];
    int rk = systematic(perm);
    if (rk != k) { fprintf(stderr, "rank %d < k\n", rk); exit(1); }
    int r = n - k;
    if (r > 20) { fprintf(stderr, "n-k too large\n"); exit(1); }
    /* parity check H = [-P^T | I]; column j of H as an r-vector */
    static int H[20][64];
    for (int i = 0; i < r; i++) for (int j = 0; j < n; j++) {
        if (j < k) H[i][j] = (3 - M[j][k + i]) % 3;
        else H[i][j] = (j - k == i) ? 1 : 0;
    }
    int h1 = r / 2, h2 = r - h1;
    long long B1 = 1, B2 = 1; for (int i = 0; i < h1; i++) B1 *= 3; for (int i = 0; i < h2; i++) B2 *= 3;
    long long S = B1 * B2;
    int ng = 2 * n;
    uint32_t **T1 = malloc(ng * sizeof *T1), **T2 = malloc(ng * sizeof *T2);
    for (int g = 0; g < ng; g++) {
        int j = g / 2, s = g % 2 + 1;
        T1[g] = malloc(B1 * sizeof(uint32_t)); T2[g] = malloc(B2 * sizeof(uint32_t));
        for (long long v = 0; v < B1; v++) {
            long long x = v, out = 0, p = 1;
            for (int i = 0; i < h1; i++) { int d = x % 3; x /= 3; out += ((d + s * H[i][j]) % 3) * p; p *= 3; }
            T1[g][v] = (uint32_t)out;
        }
        for (long long v = 0; v < B2; v++) {
            long long x = v, out = 0, p = 1;
            for (int i = 0; i < h2; i++) { int d = x % 3; x /= 3; out += ((d + s * H[h1 + i][j]) % 3) * p; p *= 3; }
            T2[g][v] = (uint32_t)out;
        }
    }
    uint8_t *dist = malloc(S); memset(dist, 255, S);
    dist[0] = 0;
    long long count[256]; memset(count, 0, sizeof count); count[0] = 1;
    long long done = 1;
    for (int w = 0; done < S; w++) {
        long long found = 0;
        for (long long s = 0; s < S; s++) if (dist[s] == w) {
            long long lo = s % B1, hi = s / B1;
            for (int g = 0; g < ng; g++) {
                long long t = T1[g][lo] + B1 * (long long)T2[g][hi];
                if (dist[t] == 255) { dist[t] = w + 1; found++; }
            }
        }
        count[w + 1] = found; done += found;
        if (!found) break;
    }
    int rho = 0;
    for (int w = 0; w < 256; w++) if (count[w]) rho = w;
    printf("coset leader weights:");
    for (int w = 0; w <= rho; w++) printf(" %d:%lld", w, count[w]);
    printf("\ncovering radius %d\n", rho);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage\n"); return 1; }
    if (!strcmp(argv[1], "mind")) {
        int T = atoi(argv[2]);
        while (readcode()) {
            int w = scan(T, NULL);
            if (w >= T) printf("ok\n"); else printf("fail %d\n", w);
            fflush(stdout);
        }
    } else if (!strcmp(argv[1], "dist")) {
        readcode();
        long long cnt[65]; memset(cnt, 0, sizeof cnt);
        int d = scan(0, cnt);
        printf("d = %d\n", d);
        for (int w = 0; w <= n; w++) if (cnt[w]) printf("%d:%lld ", w, cnt[w]);
        printf("\n");
    } else if (!strcmp(argv[1], "coset")) {
        readcode();
        cosets();
    }
    return 0;
}
