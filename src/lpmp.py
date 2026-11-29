"""Delsarte LP with table lookups in multiprecision (SoPlex), certificate checked exactly.

Normalized dual LP (all coefficients in [-1,1]):
    maximize z - eps * sum_j y_j,    eps = 1/(q^m-1)
    s.t.  z + sum_j Kt_j(w) y_j <= 0   (w admissible),   Kt_j(w) = K_j(w)/K_j(0),
          0 <= y_j <= 1, or -1 <= y_j <= 1 if the j-th weight on the other side vanishes.
SoPlex solves it in floating point with PREC decimal digits. The solution is turned into exact
rationals and checked by lpbound.farkas_value; only a verified certificate counts.
"""
import sys as _sys
if hasattr(_sys, 'set_int_max_str_digits'): _sys.set_int_max_str_digits(0)
import os, re, subprocess, tempfile
from fractions import Fraction
from decimal import Decimal, getcontext
from lpbound import kraw, exclusions, farkas_value, cwb, cw_value, extra_rows

SOPLEX = os.environ.get('SOPLEX', 'soplex')
PREC = int(os.environ.get('PREC', '80'))
# exact reading of the (rounded) decimal data, floating point solve with iterative refinement to an exact solution
MODE = os.environ.get('MODE', '--readmode=1 --solvemode=1 -f0 -o0')

def dec(fr):
    getcontext().prec = PREC
    return format(Decimal(fr.numerator) / Decimal(fr.denominator), 'f') if fr else '0'

def lp_text(q, n, m, X, Zother):
    K = kraw(q, n)
    J = range(1, n + 1)
    Kt = {(j, w): Fraction(K[j][w], K[j][0]) for j in J for w in X}
    eps = Fraction(1, q ** m - 1)
    def term(c, v):
        s = dec(abs(c))
        return f'{"-" if c < 0 else "+"} {s} {v}'
    out = ['Maximize', ' obj: + 1 z ' + ' '.join(term(-eps, f'y{j}') for j in J), 'Subject To']
    for w in X:
        out.append(f' w{w}: + 1 z ' + ' '.join(term(Kt[(j, w)], f'y{j}') for j in J if Kt[(j, w)] != 0) + ' <= 0')
    out.append('Bounds')
    out.append(' z free')
    for j in J:
        out.append(f' -1 <= y{j} <= 1' if j in Zother else f' 0 <= y{j} <= 1')
    out.append('End')
    return '\n'.join(out) + '\n'

def mp_test(q, n, k, d, u, timeout=1800):
    ZA, ZB = exclusions(q, n, k, d, u)
    if k <= n - k: side, m, X, Zother = 'code', k, [w for w in range(1, n + 1) if w not in ZA], set(ZB)
    else:          side, m, X, Zother = 'dual', n - k, [j for j in range(1, n + 1) if j not in ZB], set(ZA)
    if m == 0: return None
    cert = {'q': q, 'n': n, 'k': k, 'd': d, 'side': side,
            'excluded_code_weights': {str(w): v for w, v in sorted(ZA.items())},
            'excluded_dual_weights': {str(j): v for j, v in sorted(ZB.items())}}
    if not X:
        cert['y'] = {}; return cert
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, 'p.lp')
        open(fn, 'w').write(lp_text(q, n, m, X, Zother))
        try:
            r = subprocess.run([SOPLEX] + MODE.split() + ['-X', '-v3', fn], capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return None
    txt = r.stdout
    if 'problem is solved [optimal]' not in txt: return None
    y = {}
    for name, val in re.findall(r'^(y\d+)\s+(\S+)\s*$', txt, re.M):
        v = Fraction(val) if '/' in val or 'e' not in val.lower() else Fraction(Decimal(val))
        if v != 0: y[int(name[1:])] = v
    if not y: return None
    val = farkas_value(q, n, m, X, Zother, y)
    if val is None or val <= 0: return None
    cert['y'] = {str(j): str(v) for j, v in y.items()}
    return cert

def lp_text_cw(q, n, k, X, ZB, c, rows):
    """LP for a certificate (y, z, lam) of the variant with A_w <= c_w and additional rows (see
    lpbound.cw_value): minimize sum_w c_w t_w + N sum_j y_j - s z + sum_i lam_i rho_i
    s.t. t_w >= sum_j Kt_j(w) y_j + z - sum_i lam_i r_{i,w}, t_w >= 0. The objective is positively
    homogeneous, so the bounds |y_j|, |z|, lam_i <= 1 lose nothing."""
    K = kraw(q, n)
    N = Fraction(1, q ** k); s = 1 - N
    def term(cf, v):
        return f'{"-" if cf < 0 else "+"} {dec(abs(cf))} {v}'
    obj = [term(c[w], f't{w}') for w in X] + [term(N, f'y{j}') for j in range(1, n + 1)] + [term(-s, 'z')]
    obj += [term(rho, f'l{i}') for i, (_, _, rho) in enumerate(rows) if rho != 0]
    out = ['Minimize', ' obj: ' + ' '.join(obj), 'Subject To']
    for w in X:
        ts = [term(-Fraction(K[j][w], K[j][0]), f'y{j}') for j in range(1, n + 1) if K[j][w]]
        ts += [term(r[w], f'l{i}') for i, (_, r, _) in enumerate(rows) if r.get(w, 0) != 0]
        out.append(f' w{w}: + 1 t{w} ' + ' '.join(ts) + ' - 1 z >= 0')
    out.append('Bounds')
    out.append(' -1 <= z <= 1')
    for j in range(1, n + 1):
        out.append(f' -1 <= y{j} <= 1' if j in ZB else f' 0 <= y{j} <= 1')
    for i in range(len(rows)):
        out.append(f' 0 <= l{i} <= 1')
    out.append('End')
    return '\n'.join(out) + '\n'

def mp_test_cw(q, n, k, d, u, timeout=1800, use_rows=True):
    """Like mp_test, with the additional restrictions A_w <= cwb(q, n, d, w) and, for q = 2 and
    d even, the inequalities of lpbound.extra_rows."""
    ZA, ZB = exclusions(q, n, k, d, u)
    X = [w for w in range(1, n + 1) if w not in ZA]
    if not X: return None
    c = {w: Fraction(cwb(q, n, d, w), q ** k) for w in X}
    rows = extra_rows(q, n, k, d, u) if use_rows else []
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, 'p.lp')
        open(fn, 'w').write(lp_text_cw(q, n, k, X, set(ZB), c, rows))
        try:
            r = subprocess.run([SOPLEX] + MODE.split() + ['-X', '-v3', fn], capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return None
    txt = r.stdout
    if 'problem is solved [optimal]' not in txt: return None
    vals = {}
    for name, val in re.findall(r'^([yzl]\d*)\s+(\S+)\s*$', txt, re.M):
        vals[name] = Fraction(val) if '/' in val or 'e' not in val.lower() else Fraction(Decimal(val))
    y = {int(nm[1:]): v for nm, v in vals.items() if nm.startswith('y') and v != 0}
    lam = {int(nm[1:]): v for nm, v in vals.items() if nm.startswith('l') and v != 0}
    z = vals.get('z', Fraction(0))
    v = cw_value(q, n, k, d, X, set(ZB), y, z, rows, lam)
    if v is None or v >= 0: return None
    cert = {'q': q, 'n': n, 'k': k, 'd': d, 'side': 'code', 'type': 'cw',
            'excluded_code_weights': {str(w): v for w, v in sorted(ZA.items())},
            'excluded_dual_weights': {str(j): v for j, v in sorted(ZB.items())},
            'y': {str(j): str(v) for j, v in y.items()}, 'z': str(z)}
    if lam:
        cert['rows'] = {rows[i][0]: str(v) for i, v in lam.items()}
    return cert
