"""Classification of m-arcs in PG(k-1,p) (m points, every k of them linearly independent) up to PGL(k,p).
Every m-arc with m >= k+1 contains a frame (k+1 points in general position), so we enumerate the arcs containing
the standard frame e_1,...,e_k,(1,...,1) and reduce them by canonical forms: for each ordered choice of k+1 points
of the arc, the unique projectivity mapping them to the standard frame; the canonical form is the smallest image.
Usage: python3 arcs.py p k m     prints the number of classes and one representative per class (as JSON)."""
import sys, json
from itertools import product, combinations, permutations

p, k, m = map(int, sys.argv[1:4])
inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]

def normalize(v):
    f = next(x for x in v if x % p); i = inv[f % p]
    return tuple(x * i % p for x in v)

pts = sorted({normalize(v) for v in product(range(p), repeat=k) if any(v)})

def rank(M):
    M = [list(r) for r in M]; rk = 0; nc = len(M[0]) if M else 0
    for c in range(nc):
        q = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if q is None: continue
        M[rk], M[q] = M[q], M[rk]; iv = inv[M[rk][c] % p]
        M[rk] = [x * iv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk

def solve(M, b):
    """x with M x = b (M square invertible), over F_p"""
    n = len(M); A = [list(M[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        q = next(i for i in range(c, n) if A[i][c] % p)
        A[c], A[q] = A[q], A[c]; iv = inv[A[c][c] % p]; A[c] = [x * iv % p for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] % p:
                f = A[i][c]; A[i] = [(x - f * y) % p for x, y in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]

def to_frame(tup):
    """matrix B with B tup_i ~ e_i (i < k) and B tup_k ~ (1,...,1)"""
    MP = [[tup[j][i] for j in range(k)] for i in range(k)]          # columns tup_0..tup_{k-1}
    b = solve(MP, list(tup[k]))                                     # tup_k = sum b_j tup_j
    # B = diag(1/b_j) MP^{-1}; compute MP^{-1} column by column
    cols = [solve(MP, [1 if i == j else 0 for i in range(k)]) for j in range(k)]
    Minv = [[cols[j][i] for j in range(k)] for i in range(k)]
    return [[Minv[i][j] * inv[b[i] % p] % p for j in range(k)] for i in range(k)]

def apply(B, v): return normalize([sum(B[i][j] * v[j] for j in range(k)) % p for i in range(k)])

frame = [tuple(1 if i == j else 0 for i in range(k)) for j in range(k)] + [tuple([1] * k)]
indep = lambda S: rank(S) == len(S)
def ok_with(arc, x):
    return all(indep(list(c) + [x]) for c in combinations(arc, k - 1))
cand = [x for x in pts if x not in frame and ok_with(frame, x)]
arcs = []
def ext(arc, cand, need):
    if need == 0: arcs.append(tuple(sorted(arc))); return
    for i, x in enumerate(cand):
        new = [y for y in cand[i + 1:] if all(indep(list(c) + [x, y]) for c in combinations(arc, k - 2))]
        ext(arc + [x], new, need - 1)
ext(frame, cand, m - k - 1)
print(f'{len(arcs)} {m}-arcs in PG({k - 1},{p}) through the standard frame', flush=True)

def canon(arc):
    best = None
    for tup in permutations(arc, k + 1):
        B = to_frame(tup)
        img = tuple(sorted(apply(B, v) for v in arc))
        if best is None or img < best: best = img
    return best
classes = {}
for a in arcs:
    c = canon(a)
    classes.setdefault(c, a)
print(f'{len(classes)} classes', flush=True)
print(json.dumps([list(map(list, c)) for c in sorted(classes)]))
