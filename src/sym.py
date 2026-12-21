"""Univariate LP with a case distinction on the dual distance and table lookups for the dual code.

Let C be an [n,k,>=d]_q code and D its dual, with minimum distance exactly j. Then D is an [n,n-k,j] code
whose dual is C, so the two lookups of the usual LP apply to D as well:
  * Y1 for D:        a word of weight w in C gives an [n-w, n-k-w+1, >=j] code (D shortened on its support);
  * residual for D:  a word of weight i in D with (q-1)i < qj gives an [n-i, n-k-1, >= j-i+ceil(i/q)] code.
Together with the lookups for C (residual, Y1), B_i = 0 for i < j, B_j >= q-1 and the constant weight bounds
(with minimum distance j for the dual side) this is one LP per j in the variables A_w.
"""
import sys, os
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lpbound import kraw, ubfun, cwb
from anch import table, excl
from anch2 import LP, solve

def sym_excl(q, n, k, d, j, u, even):
    """excluded weights of C and D if D has minimum distance exactly j (j = None: at least the smallest
    dual distance allowed by Y1)"""
    ZA, ZB = excl(q, n, k, d, u, even)
    if j is None:
        j = next((i for i in range(1, n + 1) if i not in ZB), n + 1)
    ZB = ZB | set(range(1, j))
    for w in range(d, n + 1):
        K1 = n - k - w + 1
        if K1 >= 1 and u(n - w, K1) < j: ZA.add(w)
    if n - k - 1 >= 1:
        for i in range(j, n + 1):
            if (q - 1) * i < q * j:
                dd = j - i + (-(-i // q))
                if dd >= 1 and u(n - i, n - k - 1) < dd: ZB.add(i)
    return ZA, ZB, j

EXTRA = os.environ.get('SYMEXTRA') == '1'

def system(q, n, k, d, u, j=None, exact_d=True, caps=True, symmetric=True, extra=None):
    even = q == 2 and d % 2 == 0
    if symmetric: ZA, ZB, jm = sym_excl(q, n, k, d, j, u, even)
    else:
        ZA, ZB = excl(q, n, k, d, u, even); jm = j
        if j is not None: ZB = ZB | set(range(1, j))
    K = kraw(q, n); Q = q ** k
    lp = LP()
    W = [w for w in range(d, n + 1) if w not in ZA]
    for w in W: lp.var(f'a{w}', cwb(q, n, d, w) if caps else None)
    lp.row('tot', {f'a{w}': 1 for w in W}, '=', Q - 1)
    if j is not None and j in ZB: lp.row('dualdist', {}, '>=', 1)      # no dual word of weight j: this case is impossible
    if exact_d: lp.row('mind', {f'a{d}': 1} if d in W else {}, '>=', q - 1)
    for i in range(1, n + 1):
        coef = {f'a{w}': K[i][w] for w in W}
        if i in ZB: lp.row(f'b{i}', coef, '=', -K[i][0])
        elif j is not None and i == j: lp.row(f'b{i}', coef, '>=', (q - 1) * Q - K[i][0])
        else: lp.row(f'b{i}', coef, '>=', -K[i][0])
        if caps and j is not None and i >= j and i not in ZB:
            c = cwb(q, n, j, i)
            if c < K[i][0]: lp.row(f'c{i}', coef, '<=', c * Q - K[i][0])
    if (EXTRA if extra is None else extra) and q == 2:
        # the additional rows of lpbound.extra_rows for binary codes (Brouwer, Johnson), without its dual rows
        from fractions import Fraction
        from math import lcm
        from lpbound import extra_rows
        for idx, (lab, r, rho) in enumerate(extra_rows(q, n, k, d, u)):
            if lab.startswith('D'): continue
            rhs = Fraction(rho) * Q
            den = lcm(rhs.denominator, *[Fraction(x).denominator for x in r.values()])
            lp.row(f'x{idx}', {f'a{w}': int(Fraction(c) * den) for w, c in r.items() if w in W}, '<=', int(rhs * den))
    return lp

def branches(q, n, k, d, u):
    even = q == 2 and d % 2 == 0
    ZA, ZB = excl(q, n, k, d, u, even)
    return [j for j in range(1, min(k + 1, u(n, n - k)) + 1) if j not in ZB]

def test(q, n, k, d, u, timeout=None, exact_d=True, **opt):
    res = {}; alive = []
    for j in branches(q, n, k, d, u):
        st = solve(system(q, n, k, d, u, j, exact_d, **opt), timeout)
        res[j] = st
        if st != 'infeasible': alive.append(j)
    return ('no code' if not alive else f'open {alive}'), res

if __name__ == '__main__':
    q, n, k, d = map(int, sys.argv[1:5])
    u = ubfun(table(sys.argv[5:], q))
    print('plain   :', solve(system(q, n, k, d, u, None, symmetric=False)))
    print('branched:', test(q, n, k, d, u))
