"""Find the entries whose upper bound from codetables.de we do not reproduce and that do not follow
from other such entries by the propagation rules ("roots").

Usage: python3 src/missing_roots.py q INDEPDIR NMAX > roots_q.txt
Greedy: process the not reproduced entries by increasing n; take the bound of codetables.de for the
first one as an assumption, propagate, and repeat with the entries that are still not reproduced.
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from propagate import closure

q, indep, NMAX = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
ct = {}
for line in open(f'cache/codetables/q{q}.txt'):
    a = list(map(int, line.split()))
    if a[1] <= NMAX: ct[(a[1], a[2])] = (a[3], a[4])
facts = []
for fn in ('data/facts_literature.txt', 'cache/facts_maruta.txt', f'{indep}/q{q}/facts_lp.txt'):
    for line in open(fn):
        f = line.split()
        if len(f) >= 5 and f[0] == 'N' and int(f[1]) == q:
            facts.append(('N', int(f[2]), int(f[3]), int(f[4]), f[5] if len(f) > 5 else '-'))
L0 = {x: 1 for x in ct}; U0 = {(n, k): n - k + 1 for (n, k) in ct}
_, U, _, _ = closure(q, L0, U0, facts)
roots = []
while True:
    weak = sorted([x for x in ct if U[x] > ct[x][1]])
    if not weak: break
    x = weak[0]
    roots.append((x, U[x], ct[x][1], len(weak)))
    facts.append(('N', x[0], x[1], ct[x][1] + 1, 'assumed'))
    _, U, _, _ = closure(q, L0, U0, facts)
for (n, k), ours, theirs, w in roots:
    print(q, n, k, ours, theirs, w)
