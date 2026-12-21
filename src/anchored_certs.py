"""Farkas certificates for the anchored linear programs (src/anch2.py with the lookups for the dual code, ANCHSYM=1).

Usage: python3 src/anchored_certs.py q n k d TABLE OUTDIR
TABLE has lines "q n k ... ub" (the last column is the upper bound used). If the linear program with the primal
anchor has no solution, it is the only case; otherwise there is one case for every dual distance j allowed by
src/anch2.branches (the dual block alone, or, if that has a solution, the combined system). The output
OUTDIR/anch_q{q}_n{n}_k{k}_d{d}.json contains for every case the rows of the linear program (name, coefficients,
relation, right-hand side), the upper bounds of the variables and the Farkas multipliers, and in "table" every
value ub_q(m,j) of TABLE that was looked up while the linear programs were built. Check with src/verify_anchored.py.
"""
import sys, os, json
os.environ['ANCHSYM'] = '1'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anch2
from anch import ubfun, table
import cert

q, n, k, d = map(int, sys.argv[1:5]); out = sys.argv[6]
u0 = ubfun(table([sys.argv[5]], q)); used = {}
def u(m, j):
    v = u0(m, j); used[(m, j)] = v; return v
cases = []
lp = anch2.system(q, n, k, d, u, None)
if anch2.solve(lp, 3600) == 'infeasible':
    cases.append(('primal', lp))
else:
    for j in anch2.branches(q, n, k, d, u):
        lpj = anch2.system(q, n, k, d, u, j, primal=False)
        if anch2.solve(lpj, 3600) != 'infeasible':
            lpj = anch2.system(q, n, k, d, u, j)
            if anch2.solve(lpj, 3600) != 'infeasible': sys.exit(f'case j={j} has a solution')
        cases.append((f'j={j}', lpj))
res = []
for name, lp in cases:
    y = cert.farkas(lp, 3600)
    if y is None or not cert.verify(lp, y): sys.exit(f'no certificate for case {name}')
    res.append({'case': name, 'rows': [[r[0], {v: str(c) for v, c in r[1].items()}, r[2], str(r[3])] for r in lp.rows],
                'ub': {v: str(b) for v, b in lp.ub.items()}, 'y': y})
    print(name, 'rows', len(lp.rows), 'certificate valid', flush=True)
os.makedirs(out, exist_ok=True)
json.dump({'q': q, 'n': n, 'k': k, 'd': d, 'cases': res, 'table': sorted([m, j, v] for (m, j), v in used.items())},
          open(os.path.join(out, f'anch_q{q}_n{n}_k{k}_d{d}.json'), 'w'))
