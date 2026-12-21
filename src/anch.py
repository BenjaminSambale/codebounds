"""Anchored linear programs for linear codes (prototype).

Let X be an [n,kap]_q code, Y its dual, and a in Y a word with support T, |T| = t, such that the only
words of Y with support in T are the multiples of a. Then the restriction of X to T is the [t,t-1,2]
code a^perp. Let
    p(c,b) = #{x in X : wt_T(x) = c, wt_{T^c}(x) = b},   m(c',b') = the same for Y.
Then p, m >= 0, p(0,0) = m(0,0) = 1,
    q^kap m(c',b') = sum_{c,b} K^t_{c'}(c) K^{n-t}_{b'}(b) p(c,b)        (split MacWilliams identity),
    m(c',0) = 0 for 0 < c' < t, m(t,0) = q-1,
    p(c,b) = 0 if a^perp has no word of weight c (c = 1, and all odd c if q = 2).

dual anchor:   X = C, a = a word of minimum weight j of the dual code (branch d^perp = j).
               The words of C vanishing on T form an [n-j,k-j+1,d] code with weight distribution p(0,.),
               and its dual has weight distribution sum_c' m(c',.)/q.
primal anchor: X = C^perp, a = a word of minimum weight d of C. m(.,b)/q summed over c is the weight
               distribution of the residual code [n-d,k-1,ceil(d/q)], and p(0,.) that of its dual.
The zero sets ZP, ZM come from table lookups for C and for the derived code.
"""
import sys, os, re, subprocess, tempfile
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
from math import comb
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lpbound import kraw, ubfun

SOPLEX = os.environ.get('SOPLEX', os.path.expanduser('~/miniforge3/envs/lpx/bin/soplex'))

def table(fns, q):
    U = {}
    for fn in fns:
        for line in open(fn):
            a = line.split()
            if len(a) < 4 or not a[0].isdigit() or int(a[0]) != q: continue
            key, v = (int(a[1]), int(a[2])), int(a[-1])
            U[key] = min(U.get(key, v), v)
    return U

def excl(q, n, k, d, u, even):
    """excluded weights of an [n,k,>=d] code (ZA) and of its dual (ZB); k <= 0: the zero code"""
    ZA = set(range(1, d)); ZB = set()
    if k <= 0: return set(range(1, n + 1)), ZB
    if even: ZA |= set(range(1, n + 1, 2))
    for w in range(d, n + 1):
        if (q - 1) * w < q * d:
            dd = d - w + (-(-w // q))
            if dd >= 1 and u(n - w, k - 1) < dd: ZA.add(w)
    for j in range(1, min(k, n) + 1):
        if u(n - j, k - j + 1) < d: ZB.add(j)
    return ZA, ZB

def E(q, t, c):
    return comb(t, c) * ((q - 1) ** c + (q - 1) * (-1) ** c) // q

def build(q, n, kap, t, ZP, ZM):
    """LP in the variables p(c,b); returns (text, variables)"""
    Kt, Kr = kraw(q, t), kraw(q, n - t)
    V = [(c, b) for c in range(t + 1) for b in range(n - t + 1)
         if (c, b) not in ZP and E(q, t, c) > 0]
    name = {v: f'p{v[0]}_{v[1]}' for v in V}
    Q = q ** kap
    L = ['Minimize', ' obj: 0 ' + name[V[0]], 'Subject To']
    for c1 in range(t + 1):
        for b1 in range(n - t + 1):
            terms = []
            for (c, b) in V:
                co = Kt[c1][c] * Kr[b1][b]
                if co: terms.append(f'{"-" if co < 0 else "+"} {abs(co)} {name[(c, b)]}')
            if (c1, b1) == (0, 0): rel = f'= {Q}'
            elif b1 == 0 and c1 == t: rel = f'= {(q - 1) * Q}'
            elif b1 == 0 or (c1, b1) in ZM: rel = '= 0'
            else: rel = '>= 0'
            if not terms:
                if rel in ('= 0', '>= 0'): continue
                return None, V            # 0 = positive: infeasible
            L.append(f' m{c1}_{b1}: ' + ' '.join(terms) + ' ' + rel)
    L.append('Bounds')
    for v in V:
        L.append(f' {name[v]} = 1' if v == (0, 0) else f' {name[v]} >= 0')
    L.append('End')
    return '\n'.join(L) + '\n', V

def solve(text, V, want_point=False, timeout=None):
    if text is None: return 'infeasible', None
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, 'p.lp')
        open(fn, 'w').write(text)
        cmd = [SOPLEX, '--readmode=1', '--solvemode=2', '-f0', '-o0', '-v3', fn]
        if want_point: cmd.insert(-2, '-X')
        try: r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired: return 'timeout', None
    st = re.search(r'problem is solved \[([^\]]*)\]', r.stdout)
    status = st.group(1) if st else 'unknown'
    if status == 'optimal':
        pt = None
        if want_point:
            pt = {}
            for c, b, val in re.findall(r'^p(\d+)_(\d+)\s+(\S+)\s*$', r.stdout, re.M):
                if Fraction(val): pt[(int(c), int(b))] = Fraction(val)
            pt.setdefault((0, 0), Fraction(1))
        return 'feasible', pt
    return status, None

def dual_sets(q, n, k, d, j, u, even):
    ZA, ZB = excl(q, n, k, d, u, even)
    ZA1, ZB1 = excl(q, n - j, k - j + 1, d, u, even)
    ZP = {(c, b) for c in range(j + 1) for b in range(n - j + 1) if (c, b) != (0, 0) and c + b in ZA}
    ZP |= {(0, b) for b in ZA1}
    ZM = {(c, b) for c in range(j + 1) for b in range(n - j + 1)
          if (c, b) != (0, 0) and (c + b < j or c + b in ZB)}
    ZM |= {(c, b) for c in range(j + 1) for b in ZB1}
    return ZP, ZM

def primal_sets(q, n, k, d, u, even):
    ZA, ZB = excl(q, n, k, d, u, even)
    dr = -(-d // q)
    ZA1, ZB1 = excl(q, n - d, k - 1, dr, u, False)
    ZP = {(c, b) for c in range(d + 1) for b in range(n - d + 1) if (c, b) != (0, 0) and c + b in ZB}
    ZP |= {(0, b) for b in ZB1}
    ZM = {(c, b) for c in range(d + 1) for b in range(n - d + 1) if (c, b) != (0, 0) and c + b in ZA}
    ZM |= {(c, b) for c in range(d + 1) for b in ZA1}
    return ZP, ZM

def branches(q, n, k, d, u, even):
    ZA, ZB = excl(q, n, k, d, u, even)
    return [j for j in range(1, min(k + 1, u(n, n - k)) + 1) if j not in ZB]

def test(q, n, k, d, u, verbose=True, timeout=None):
    """returns 'no code' if every case is infeasible"""
    even = q == 2 and d % 2 == 0
    res = {}
    ZA, ZB = excl(q, n, k, d, u, even)
    if u(n, k) <= d:
        ZP, ZM = primal_sets(q, n, k, d, u, even)
        st, _ = solve(*build(q, n, n - k, d, ZP, ZM), timeout=timeout)
        res['primal'] = st
        if verbose: print(f'  primal anchor: {st}', flush=True)
        if st == 'infeasible': return 'no code', res
    J = branches(q, n, k, d, u, even)
    alive = []
    for j in J:
        ZP, ZM = dual_sets(q, n, k, d, j, u, even)
        st, _ = solve(*build(q, n, k, j, ZP, ZM), timeout=timeout)
        res[j] = st
        if verbose: print(f'  dual distance {j}: {st}', flush=True)
        if st != 'infeasible': alive.append(j)
    return ('no code' if not alive else f'open {alive}'), res

if __name__ == '__main__':
    q, n, k, d = map(int, sys.argv[1:5])
    u = ubfun(table(sys.argv[5:], q))
    print(f'[{n},{k},{d}]_{q}', flush=True)
    print(test(q, n, k, d, u)[0])
