"""Check the certificates of the anchored linear programs (src/anchored_certs.py) and print the facts "N q n k d".

Usage: python3 src/verify_anchored.py CERT.json ...
For every case the Farkas multipliers y (y_r >= 0 for rows >=, y_r <= 0 for rows <=, free for =, and multipliers
s_v <= 0 for the upper bounds x_v <= U_v) must satisfy sum_r y_r a_{r,v} + s_v <= 0 for every variable v and
sum_r y_r rhs_r + sum_v s_v U_v > 0. Since all variables are nonnegative, the system has no solution. Moreover, the
cases must cover all dual distances that src/anch2.branches allows for the stored table values (or consist of the
primal case alone). This program checks the certificates against the stored linear programs; that the rows are
valid for every code is the content of src/anch2.py (validated on random codes).
"""
import sys, os, json
from fractions import Fraction
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def farkas_ok(case):
    y = {k: Fraction(v) for k, v in case['y'].items()}
    ub = {v: Fraction(b) for v, b in case['ub'].items()}
    col = {}; total = Fraction(0); names = set()
    for name, coef, rel, rhs in case['rows']:
        names.add(name); m = y.get(name, Fraction(0))
        if m == 0: continue
        if (rel == '>=' and m < 0) or (rel == '<=' and m > 0): return False
        total += m * Fraction(rhs)
        for v, c in coef.items(): col[v] = col.get(v, 0) + m * Fraction(c)
    for key, m in y.items():
        if key.startswith('ub:'):
            v = key[3:]
            if v not in ub or m > 0: return False
            total += m * ub[v]; col[v] = col.get(v, 0) + m
        elif key not in names: return False
    return total > 0 and all(c <= 0 for c in col.values())

bad = 0
for fn in sys.argv[1:]:
    c = json.load(open(fn))
    q, n, k, d = c['q'], c['n'], c['k'], c['d']
    ok = all(farkas_ok(case) for case in c['cases'])
    names = [case['case'] for case in c['cases']]
    if ok and names != ['primal']:
        import anch2
        from anch import ubfun
        u = ubfun({(m, j): v for m, j, v in c['table']})
        ok = names == [f'j={j}' for j in anch2.branches(q, n, k, d, u)]
    if ok: print(f'N {q} {n} {k} {d} ANCH')
    else: bad += 1; print('INVALID', fn, file=sys.stderr)
print(f'{bad} invalid', file=sys.stderr)
