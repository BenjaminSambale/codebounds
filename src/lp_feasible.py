"""Feasible points of the linear program of lpbound (conditions (a)-(d), q > 2), checked exactly.

Solve (needs SoPlex and bounds tables):
    python3 src/lp_feasible.py solve q n k d BZERO OUT.json TABLE [TABLE ...]
  The upper bounds used for the excluded weights are the pointwise minimum of all TABLEs (lines
  "q n k [lb] ub"). BZERO > 0 additionally requires B_j = 0 for 1 <= j <= BZERO.
Check (no solver, no tables):
    python3 src/lp_feasible.py check FILE.json [FILE.json ...]

A point consists of the excluded code weights ZA, the excluded dual weights ZB and rational A_w with
    A_w = 0 for w in ZA, 0 <= A_w <= cwb(q,n,d,w), sum_{w>=1} A_w = q^k - 1,
    q^k B_j = K_j(0) + sum_w K_j(w) A_w >= 0, = 0 for j in ZB,
    q^k B_j <= q^k cwb(q,n,dd,j) for j >= dd not in ZB, where dd is the smallest positive j not in ZB.
Smaller tables exclude more weights, and every condition only gets weaker when ZA or ZB shrinks
(dd can only decrease, and cwb(q,n,dd,j) is monotone in dd). Hence a point that is feasible for the
stored ZA and ZB shows that the linear program has a solution for every table whose exclusions are
contained in them.
"""
import sys, os, re, json, subprocess, tempfile
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
sys.path.insert(0, os.path.dirname(__file__))
from fractions import Fraction
from lpbound import kraw, exclusions, cwb, ubfun

SOPLEX = os.environ.get('SOPLEX', 'soplex')

def table(fns, q):
    U = {}
    for fn in fns:
        for line in open(fn):
            a = line.split()
            if len(a) < 4 or not a[0].isdigit() or int(a[0]) != q: continue
            key, v = (int(a[1]), int(a[2])), int(a[-1])
            U[key] = min(U.get(key, v), v)
    return U

def conditions(q, n, k, d, ZA, ZB):
    K = kraw(q, n)
    X = [w for w in range(1, n + 1) if w not in ZA]
    dd = 1
    while dd in ZB: dd += 1
    cap = {w: cwb(q, n, d, w) for w in X}
    bcap = {j: cwb(q, n, dd, j) for j in range(dd, n + 1) if j not in ZB and cwb(q, n, dd, j) < K[j][0]}
    return K, X, cap, bcap

def check(p):
    q, n, k, d = p['q'], p['n'], p['k'], p['d']
    ZA, ZB = set(p['ZA']), set(p['ZB'])
    K, X, cap, bcap = conditions(q, n, k, d, ZA, ZB)
    A = {int(w): Fraction(v) for w, v in p['A'].items()}
    if any(w in ZA or not 1 <= w <= n for w in A): return False
    if not set(range(1, d)) <= ZA: return False
    Q = q ** k
    if sum(A.values()) != Q - 1: return False
    if any(not 0 <= A.get(w, 0) <= cap[w] for w in X): return False
    for j in range(1, n + 1):
        s = K[j][0] + sum(K[j][w] * v for w, v in A.items())
        if j in ZB:
            if s != 0: return False
        elif s < 0 or (j in bcap and s > Q * bcap[j]):
            return False
    return True

def solve(q, n, k, d, bz, tables):
    u = ubfun(table(tables, q))
    ZA, ZB = exclusions(q, n, k, d, u)
    ZA, ZB = set(ZA), set(ZB) | set(range(1, bz + 1))
    K, X, cap, bcap = conditions(q, n, k, d, ZA, ZB)
    Q = q ** k
    def lin(j):
        return ' '.join(f'{"-" if K[j][w] < 0 else "+"} {abs(K[j][w])} a{w}' for w in X if K[j][w])
    L = ['Minimize', ' obj: ' + ' + '.join(f'0 a{w}' for w in X), 'Subject To',
         ' tot: ' + ' '.join(f'+ 1 a{w}' for w in X) + f' = {Q - 1}']
    for j in range(1, n + 1):
        if not any(K[j][w] for w in X): continue
        if j in ZB:
            L.append(f' z{j}: {lin(j)} = {-K[j][0]}')
        else:
            L.append(f' p{j}: {lin(j)} >= {-K[j][0]}')
            if j in bcap:
                L.append(f' c{j}: {lin(j)} <= {Q * bcap[j] - K[j][0]}')
    L.append('Bounds')
    for w in X: L.append(f' 0 <= a{w} <= {cap[w]}')
    L.append('End')
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, 'p.lp')
        open(fn, 'w').write('\n'.join(L) + '\n')
        r = subprocess.run([SOPLEX, '--readmode=1', '--solvemode=2', '-f0', '-o0', '-X', '-v3', fn],
                           capture_output=True, text=True)
    if 'problem is solved [optimal]' not in r.stdout: return None
    A = {}
    for w, val in re.findall(r'^a(\d+)\s+(\S+)\s*$', r.stdout, re.M):
        if Fraction(val): A[w] = str(Fraction(val))
    return {'q': q, 'n': n, 'k': k, 'd': d, 'ZA': sorted(ZA), 'ZB': sorted(ZB), 'A': A}

def main():
    if sys.argv[1] == 'solve':
        q, n, k, d, bz = map(int, sys.argv[2:7])
        p = solve(q, n, k, d, bz, sys.argv[8:])
        if p is None or not check(p):
            print(f'[{n},{k},{d}]_{q}: no feasible point'); sys.exit(1)
        json.dump(p, open(sys.argv[7], 'w'))
        print(f'[{n},{k},{d}]_{q}: feasible, ZB = {p["ZB"]}')
    else:
        bad = 0
        for fn in sys.argv[2:]:
            p = json.load(open(fn))
            ok = check(p)
            bad += not ok
            print(f'[{p["n"]},{p["k"]},{p["d"]}]_{p["q"]} ZB={p["ZB"]}:', 'feasible' if ok else 'INVALID')
        sys.exit(1 if bad else 0)

if __name__ == '__main__':
    main()
