"""Nonexistence of a ternary [24,8,12] code.

Usage: python3 src/no_24_8_12_ternary.py

Let C be a [24,8,12]_3 code and i a coordinate where not all words of C vanish. Shortening C at i gives
a [23,7,>=12]_3 code C'; by the Griesmer bound its minimum distance is 12, and by I. Bouyukliev,
J. Simonis, Some new results for optimal ternary linear codes, IEEE Trans. Inform. Theory 48 (2002),
981-985, Theorem 14, a [23,7,12]_3 code is unique up to equivalence. Hence, after a monomial
transformation, C is spanned by C' x {0} and a word (c', 1). For x in C' and a nonzero scalar t,
wt(t(c',1) + (x,0)) = 1 + wt(c' + x/t) >= 12, so c' has distance at least 11 from C'. Thus the
covering radius of C' would be at least 11.

This script takes the generator matrix of the [23,7,12]_3 code stored on codetables.de, checks its
minimum distance and computes the weights of all 3^16 coset leaders by a breadth first search on the
syndromes. A covering radius of at most 10 proves that there is no [24,8,12]_3 code.
"""
import numpy as np
from itertools import product

G = [
    [1, 0, 0, 0, 0, 0, 0, 0, 1, 2, 2, 0, 0, 1, 0, 1, 1, 2, 2, 2, 2, 1, 0],
    [0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 2, 1, 0, 1, 2, 0, 2, 1, 1, 0, 0, 2, 2],
    [0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 2, 1, 1, 1, 1, 0, 0, 2, 2, 0, 2, 0, 1],
    [0, 0, 0, 1, 0, 0, 0, 1, 0, 2, 2, 0, 1, 2, 2, 1, 0, 1, 1, 1, 2, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 2, 2, 0, 0, 1, 1, 2, 2, 1, 1, 0, 0, 1, 1, 2, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 1, 2, 0, 2, 1, 2, 2, 0, 1, 0, 0, 2, 1, 1],
    [0, 0, 0, 0, 0, 0, 1, 2, 1, 1, 0, 1, 1, 1, 0, 1, 2, 2, 0, 2, 0, 0, 2],
]
q, k, n = 3, 7, 23
r = n - k
G = np.array(G, dtype=np.int64)

# minimum distance of C'
words = np.array(list(product(range(q), repeat=k)), dtype=np.int64) @ G % q
wts = np.count_nonzero(words, axis=1)
dmin = wts[wts > 0].min()
print('minimum distance of the [23,7] code:', dmin)
assert dmin == 12
enum = {int(w): int(c) for w, c in zip(*np.unique(wts, return_counts=True))}
print('weight distribution:', enum)
assert enum == {0: 1, 12: 472, 15: 1020, 18: 668, 21: 26}   # as in Theorem 14 of Bouyukliev-Simonis

# parity check matrix H = [-P^T | I] for G = [I | P]
P = G[:, k:]
assert (G[:, :k] == np.eye(k, dtype=np.int64)).all()
H = np.concatenate([(-P.T) % q, np.eye(r, dtype=np.int64)], axis=1)
assert ((G @ H.T) % q == 0).all()

# syndromes as integers in base 3; addition of a fixed column via two tables for the low and high 8 trits
h = r // 2
B = q ** h
digits = np.array(list(product(range(q), repeat=h)), dtype=np.int64)[:, ::-1]   # digits[v][i] = i-th trit of v
powers = q ** np.arange(h, dtype=np.int64)
def table(col):
    return (((digits + col) % q) @ powers).astype(np.int64)
gens = []
for j in range(n):
    for t in range(1, q):
        col = (t * H[:, j]) % q
        gens.append((table(col[:h]), table(col[h:])))

dist = np.full(q ** r, 255, dtype=np.uint8)
dist[0] = 0
frontier = np.array([0], dtype=np.int64)
w = 0
counts = [1]
while frontier.size:
    lo, hi = frontier % B, frontier // B
    w += 1
    for tl, th in gens:               # one generator at a time keeps the memory small
        cand = tl[lo] + B * th[hi]
        cand = cand[dist[cand] == 255]
        dist[cand] = w
    frontier = np.flatnonzero(dist == w)
    if frontier.size: counts.append(int(frontier.size))
print('number of cosets with leader weight 0, 1, ...:', counts)
print('total', sum(counts), 'of', q ** r)
assert sum(counts) == q ** r
rho = len(counts) - 1
print('covering radius:', rho)
print('hence there is no [24,8,12]_3 code' if rho <= 10 else 'no conclusion')
