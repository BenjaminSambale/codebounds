"""Farkas certificates for the anchored LPs, found by SoPlex in exact arithmetic and checked with Fractions.

The system is: x_v >= 0 (x_v <= U_v for some v), rows  sum_v a_{r,v} x_v  (=, >=, <=)  rhs_r.
Certificate: multipliers y_r (y_r >= 0 for >=, y_r <= 0 for <=, free for =) and s_v <= 0 for the upper bounds with
    sum_r y_r a_{r,v} + s_v <= 0 for every v      and      sum_r y_r rhs_r + sum_v s_v U_v > 0.
Then 0 >= sum_v (sum_r y_r a_{r,v} + s_v) x_v >= sum_r y_r rhs_r + sum_v s_v U_v > 0, a contradiction.
"""
import sys, os, re, json, subprocess, tempfile
from fractions import Fraction
from anch import SOPLEX

def farkas(lp, timeout=None):
    for name, coef, rel, rhs in lp.rows:
        if not coef: return {name: 1 if rel != '<=' and rhs > 0 else -1}
    cols = {}
    for i, (name, coef, rel, rhs) in enumerate(lp.rows):
        for v, c in coef.items(): cols.setdefault(v, []).append((i, c))
    ubv = [v for v in lp.ub if v in cols]
    def term(c, v): return f'{"-" if c < 0 else "+"} {abs(c)} {v}'
    obj = [term(rhs, f'y{i}') for i, (_, _, _, rhs) in enumerate(lp.rows) if rhs]
    obj += [term(lp.ub[v], f's{i}') for i, v in enumerate(ubv) if lp.ub[v]]
    L = ['Maximize', ' obj: ' + ' '.join(obj), 'Subject To']
    si = {v: i for i, v in enumerate(ubv)}
    for ci, (v, lst) in enumerate(cols.items()):
        t = [term(c, f'y{i}') for i, c in lst]
        if v in si: t.append(f'+ 1 s{si[v]}')
        L.append(f' c{ci}: ' + ' '.join(t) + ' <= 0')
    L.append('Bounds')
    for i, (_, _, rel, _) in enumerate(lp.rows):
        L.append(f' -1 <= y{i} <= 1' if rel == '=' else f' 0 <= y{i} <= 1' if rel == '>=' else f' -1 <= y{i} <= 0')
    for i in range(len(ubv)): L.append(f' -1 <= s{i} <= 0')
    L.append('End')
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, 'f.lp')
        open(fn, 'w').write('\n'.join(L) + '\n')
        try: r = subprocess.run([SOPLEX, '--readmode=1', '--solvemode=2', '-f0', '-o0', '-X', '-v3', fn],
                                capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired: return None
    if 'problem is solved [optimal]' not in r.stdout: return None
    y = {}
    for kind, i, val in re.findall(r'^([ys])(\d+)\s+(\S+)\s*$', r.stdout, re.M):
        if Fraction(val):
            y[lp.rows[int(i)][0] if kind == 'y' else 'ub:' + ubv[int(i)]] = str(Fraction(val))
    return y

def verify(lp, y):
    """exact check of a certificate for the system lp"""
    y = {k: Fraction(v) for k, v in y.items()}
    col = {}; total = Fraction(0); names = set()
    for name, coef, rel, rhs in lp.rows:
        names.add(name)
        m = y.get(name, 0)
        if not m: continue
        if (rel == '>=' and m < 0) or (rel == '<=' and m > 0): return False
        total += m * rhs
        for v, c in coef.items(): col[v] = col.get(v, 0) + m * c
    for k, m in y.items():
        if k.startswith('ub:'):
            v = k[3:]
            if v not in lp.ub or m > 0: return False
            total += m * lp.ub[v]; col[v] = col.get(v, 0) + m
        elif k not in names: return False
    return total > 0 and all(c <= 0 for c in col.values())
