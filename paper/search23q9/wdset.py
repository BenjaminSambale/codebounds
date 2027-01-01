"""Set of hyperplane intersection distributions (equivalently, weight distributions of the [n,5]_9 code spanned by the
rows) of the point sets in the SOLUTION lines of a log (field encoding a + 3b = a + b*i, i^2 = -1).
Usage: wdset.py LOG  -> number of solutions, distinct distributions (entry j = number of hyperplanes with j points)."""
import sys
import itertools
import numpy as np

q = 9


def fmul(a, b):
    x0, x1, y0, y1 = a % 3, a // 3, b % 3, b // 3
    return (x0 * y0 - x1 * y1) % 3 + 3 * ((x0 * y1 + x1 * y0) % 3)


ADD = np.array([[(a % 3 + b % 3) % 3 + 3 * ((a // 3 + b // 3) % 3) for b in range(q)] for a in range(q)], dtype=np.uint8)
MUL = np.array([[fmul(a, b) for b in range(q)] for a in range(q)], dtype=np.uint8)
hyp = np.array([v for v in itertools.product(range(q), repeat=5) if any(v) and v[next(i for i in range(5) if v[i])] == 1],
               dtype=np.uint8)  # 7381 normalized vectors
dists = {}
nsol = 0
for line in open(sys.argv[1]):
    if not line.startswith('SOLUTION'):
        continue
    nsol += 1
    pts = line.split()[1:]
    P = np.array([[int(p[i]) for p in pts] for i in range(5)], dtype=np.uint8)  # 5 x n
    D = np.zeros((hyp.shape[0], P.shape[1]), dtype=np.uint8)
    for i in range(5):
        D = ADD[D, MUL[hyp[:, i][:, None], P[i][None, :]]]
    k = (D == 0).sum(axis=1)
    key = tuple(np.bincount(k, minlength=P.shape[1] + 1))
    dists[key] = dists.get(key, 0) + 1
print(sys.argv[1], 'solutions', nsol, 'distinct distributions', len(dists))
for key in sorted(dists):
    print(' '.join(map(str, key)), dists[key])
