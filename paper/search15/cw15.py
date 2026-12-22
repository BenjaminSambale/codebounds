"""Coset weights of the [8,2,7]_7 code C2 (doubly extended Reed-Solomon code), needed by search15.py.
Syndromes s = H2 x in F_7^6, encoded as integers in base 7. Writes cw15.npy and H2.npy to the current directory."""
import numpy as np
from itertools import product
p = 7
G2 = np.array([[1] * 7 + [0], list(range(7)) + [1]], dtype=np.int64)
# parity check H2 (6 x 8): kernel of G2
def nullspace(M):
    M = [[int(x) for x in r] for r in M]; m = len(M[0]); piv = []; r = 0
    for c in range(m):
        q = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if q is None: continue
        M[r], M[q] = M[q], M[r]; inv = pow(M[r][c], p - 2, p); M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(m) if c not in piv]; B = []
    for f in free:
        v = [0] * m; v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i][f]) % p
        B.append(v)
    return np.array(B, dtype=np.int64)
H2 = nullspace(G2)
assert H2.shape == (6, 8) and not ((G2 @ H2.T) % p).any()
pw = p ** np.arange(6)
cols = [(H2[:, i] * a) % p for i in range(8) for a in range(1, p)]
colint = np.array([int((c * pw).sum()) for c in cols])
def addint(s, t):  # add syndromes as integers digitwise mod 7
    a = (s[..., None] // pw) % p; b = (t[..., None] // pw) % p
    return (((a + b) % p) * pw).sum(-1)
N = p ** 6
cw = np.full(N, -1, dtype=np.int64); cw[0] = 0; front = np.array([0]); w = 0
while len(front):
    w += 1
    nxt = addint(front[:, None], colint[None, :]).ravel()
    nxt = np.unique(nxt); nxt = nxt[cw[nxt] < 0]
    cw[nxt] = w; front = nxt
print('coset weight distribution', {int(k): int((cw == k).sum()) for k in range(cw.max() + 1)})
np.save('cw15.npy', cw); np.save('H2.npy', H2)
