"""For each SOLUTION line: number of points and the distribution of hyperplane intersection sizes."""
import sys, itertools
P = 7
hps = [h for h in itertools.product(range(P), repeat=5) if any(h) and next(x for x in h if x) == 1]
for line in sys.stdin:
    if not line.startswith('SOLUTION'): continue
    S = [[int(c) for c in w] for w in line.split()[1:]]
    dist = {}
    for h in hps:
        k = sum(1 for x in S if sum(a * b for a, b in zip(h, x)) % P == 0); dist[k] = dist.get(k, 0) + 1
    print(len(S), sorted(dist.items()))
