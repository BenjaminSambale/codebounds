"""Independent check: weight distribution of C from the weight distribution of C^perp (MacWilliams).
Usage: python3 mw.py p row1 row2 ...   (rows of a generator matrix of C as digit strings)"""
import sys
from itertools import product
from math import comb
p = int(sys.argv[1]); G = [[int(c) for c in r] for r in sys.argv[2:]]; n = len(G[0])
def rref(M):
    M = [r[:] for r in M]; piv = []; rk = 0
    for c in range(n):
        q = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if q is None: continue
        M[rk], M[q] = M[q], M[rk]; iv = pow(M[rk][c], p - 2, p); M[rk] = [x * iv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        piv.append(c); rk += 1
    return M[:rk], piv
R, piv = rref(G); k = len(R)
H = []
for f in [c for c in range(n) if c not in piv]:
    v = [0] * n; v[f] = 1
    for i, c in enumerate(piv): v[c] = (-R[i][f]) % p
    H.append(v)
assert all(sum(a * b for a, b in zip(g, h)) % p == 0 for g in G for h in H)
B = [0] * (n + 1)
for co in product(range(p), repeat=len(H)):
    w = [sum(c * h[i] for c, h in zip(co, H)) % p for i in range(n)]
    B[sum(1 for x in w if x)] += 1
K = lambda j, w: sum((-1) ** i * (p - 1) ** (j - i) * comb(w, i) * comb(n - w, j - i) for i in range(j + 1))
A = [sum(B[w] * K(j, w) for w in range(n + 1)) for j in range(n + 1)]
assert all(a % p ** len(H) == 0 for a in A)
A = [a // p ** len(H) for a in A]
print(f'[{n},{k}]_{p}: A_w for w = 0..{n}:', A, ' d =', next(w for w in range(1, n + 1) if A[w]))
