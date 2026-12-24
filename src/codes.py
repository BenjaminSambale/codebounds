"""Codes found here (lower bounds better than codetables.de), stored with a parity check matrix in
paper/search*/codes.json as {"q", "n", "k", "d", "parity_check": [rows as digit strings]} (q prime).

check(c) verifies that the parity check matrix has rank n - k and that the code has minimum distance d: the weight
distribution of the code is computed from that of the dual code (all q^(n-k) words) by the MacWilliams identities.
Usage: python3 src/codes.py   checks all stored codes."""
import glob, json
from itertools import product
from math import comb

def rank(M, p):
    M = [r[:] for r in M]; rk = 0
    for c in range(len(M[0])):
        i0 = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if i0 is None: continue
        M[rk], M[i0] = M[i0], M[rk]; iv = pow(M[rk][c], p - 2, p); M[rk] = [x * iv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk

def weight_distribution(c):
    p, n = c['q'], c['n']
    H = [[int(x) for x in row] for row in c['parity_check']]
    assert all(len(row) == n for row in H) and len(H) == n - c['k'] and rank(H, p) == n - c['k']
    B = [0] * (n + 1)
    for co in product(range(p), repeat=len(H)):
        B[sum(1 for i in range(n) if sum(a * h[i] for a, h in zip(co, H)) % p)] += 1
    K = lambda j, w: sum((-1) ** i * (p - 1) ** (j - i) * comb(w, i) * comb(n - w, j - i) for i in range(j + 1))
    A = [sum(B[w] * K(j, w) for w in range(n + 1)) for j in range(n + 1)]
    assert all(a % p ** len(H) == 0 for a in A)
    return [a // p ** len(H) for a in A]

def check(c):
    A = weight_distribution(c)
    d = next(w for w in range(1, c['n'] + 1) if A[w])
    if d != c['d']:
        raise SystemExit(f'code [{c["n"]},{c["k"]},{c["d"]}]_{c["q"]}: minimum distance {d}')
    return A

def load(q=None):
    out = []
    for fn in sorted(glob.glob('paper/search*/codes.json')):
        for c in json.load(open(fn)):
            if q is None or c['q'] == q:
                out.append(dict(c, file=fn))
    return out

if __name__ == '__main__':
    for c in load():
        A = check(c)
        print(f'[{c["n"]},{c["k"]},{c["d"]}]_{c["q"]} ({c["file"]}): A_{c["d"]} = {A[c["d"]]}')
