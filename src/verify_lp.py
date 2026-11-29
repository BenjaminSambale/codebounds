"""Verify LP certificates in exact arithmetic against a bounds table.

Usage: python3 verify_lp.py BOUNDS CERT.json [CERT.json ...]

A certificate proves that there is no [n,k,d]_q code. It is valid if every excluded weight is
justified by the upper bounds in BOUNDS and if the Farkas inequality holds exactly.
"""
import sys as _sys
if hasattr(_sys, 'set_int_max_str_digits'): _sys.set_int_max_str_digits(0)
import sys, json
from fractions import Fraction
from lpbound import load, ubfun, kraw, cw_value, extra_rows

def verify(cert, u):
    q, n, k, d = cert['q'], cert['n'], cert['k'], cert['d']
    ZA = {int(w): v for w, v in cert['excluded_code_weights'].items()}
    ZB = {int(j): v for j, v in cert['excluded_dual_weights'].items()}
    for w, v in ZA.items():
        if v[0] == 'range': assert 1 <= w < d
        elif v[0] == 'even': assert q == 2 and d % 2 == 0 and w % 2 == 1
        elif v[0] == 'residual':
            _, m, j, dd = v
            assert (m, j) == (n - w, k - 1) and (q - 1) * w < q * d and dd == d - w + (-(-w // q)) and u(m, j) < dd
        else: raise AssertionError(v)
    for j, v in ZB.items():
        _, m, i, dd = v
        assert v[0] == 'Y1' and 1 <= j <= k and (m, i, dd) == (n - j, k - j + 1, d) and u(m, i) < d
    if cert.get('type') == 'cw':
        X = [w for w in range(1, n + 1) if w not in ZA]
        y = {int(j): Fraction(v) for j, v in cert['y'].items()}
        rows, lam = [], {}
        if 'rows' in cert:
            rows = extra_rows(q, n, k, d, u)
            idx = {lab: i for i, (lab, _, _) in enumerate(rows)}
            if any(lab not in idx for lab in cert['rows']): return False
            lam = {idx[lab]: Fraction(v) for lab, v in cert['rows'].items()}
        v = cw_value(q, n, k, d, X, set(ZB), y, Fraction(cert['z']), rows, lam)
        return v is not None and v < 0
    if cert['side'] == 'code': m, X, Zother = k, [w for w in range(1, n + 1) if w not in ZA], set(ZB)
    else:                      m, X, Zother = n - k, [j for j in range(1, n + 1) if j not in ZB], set(ZA)
    if not X: return True
    y = {int(j): Fraction(v) for j, v in cert['y'].items()}
    K = kraw(q, n)
    if any(v < 0 and j not in Zother for j, v in y.items()): return False
    z = min(-sum(v * Fraction(K[j][w], K[j][0]) for j, v in y.items()) for w in X)
    return z - Fraction(1, q ** m - 1) * sum(y.values()) > 0

if __name__ == '__main__':
    q, L, U = load(sys.argv[1]); u = ubfun(U); ok = True
    for fn in sys.argv[2:]:
        r = verify(json.load(open(fn)), u)
        print(fn, 'valid' if r else 'INVALID'); ok &= r
    sys.exit(0 if ok else 1)
