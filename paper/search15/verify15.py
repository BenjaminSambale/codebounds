"""Build the [15,8] code from syndromes s_2..s_7 (s_1 = 0) as in search15.py and compute its weight distribution.
Usage: python3 verify15.py s2 s3 s4 s5 s6 s7"""
import sys
import numpy as np
from itertools import product
p = 7; N = p ** 6; pw = p ** np.arange(6)
H2 = np.load('H2.npy')
G2 = np.array([[1] * 7 + [0], list(range(7)) + [1]])
def rep(s):   # some x in F_7^8 with H2 x = s
    digs = (s // pw) % p
    # solve linear system mod p via Gaussian elimination on [H2 | s]
    A = np.concatenate([H2 % p, digs[:, None]], axis=1).astype(np.int64)
    piv = []; r = 0
    for c in range(8):
        q = next((i for i in range(r, 6) if A[i, c]), None)
        if q is None: continue
        A[[r, q]] = A[[q, r]]; A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        for i in range(6):
            if i != r and A[i, c]: A[i] = (A[i] - A[i, c] * A[r]) % p
        piv.append(c); r += 1
    x = np.zeros(8, dtype=np.int64)
    for i, c in enumerate(piv): x[c] = A[i, 8]
    assert (toint(H2 @ x % p) == s)
    return x
def toint(d): return int((d * pw).sum())
s = [0] + list(map(int, sys.argv[1:7]))
rows = []
for i in range(1, 7):
    y = np.zeros(7, dtype=np.int64); y[i] = 1; y[0] = p - 1
    rows.append(np.concatenate([y, rep(s[i])]))
for g in G2: rows.append(np.concatenate([np.zeros(7, dtype=np.int64), g]))
G = np.array(rows) % p
coef = np.array(list(product(range(p), repeat=8)), dtype=np.int64)
W = np.zeros(16, dtype=np.int64)
for i in range(0, len(coef), 500000):
    C = (coef[i:i + 500000] @ G) % p
    W += np.bincount((C != 0).sum(axis=1), minlength=16)
print('dimension 8:', W.sum() == p ** 8, 'weights', {w: int(c) for w, c in enumerate(W) if c}, 'd =', min(w for w in range(1, 16) if W[w]))
