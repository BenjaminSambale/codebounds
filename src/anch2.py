"""Anchored linear programs, version 2: coset profiles, both anchors in one LP, constant weight bounds.

Block (X, Y = X^perp, anchor a in Y of weight t = minimum weight of Y, T = supp a, X|_T = a^perp):
  x(c,b)  = #{z in X : wt_T(z) = c, wt_{T^c}(z) = b} >= 0, zero if a^perp has no word of weight c,
  f(pi,b) = number of cosets v + <a> in Y, v not in <a>, with wt_{T^c}(v) = b >= 1 and profile pi, where
            pi is the multiset of the numbers n_l = #{i in T : v_i + l a_i = 0}, l in F_q. They sum to t,
            and v + l a has weight t - n_l + b, which is an admissible weight of Y (so n_l <= b).
  y(c',b) = sum_pi #{l : n_l = t - c'} f(pi,b) for b >= 1, y(0,0) = 1, y(t,0) = q-1, y(c',0) = 0 otherwise,
  q^kap y(c',b') = sum_{c,b} K^t_{c'}(c) K^{n-t}_{b'}(b) x(c,b).
dual block:   X = C, a = minimum weight word of C^perp (weight j). x(0,.) is the weight distribution of
              the [n-j,k-j+1,d] code of the words of C vanishing on T.
primal block: X = C^perp, a = minimum weight word of C (weight d).
Both blocks describe the same code, so their weight distributions A and B agree.
"""
import sys, os, re, subprocess, tempfile
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lpbound import kraw, ubfun, cwb
from anch import table, excl, E, SOPLEX

def partitions(total, parts, maxpart):
    """nonincreasing tuples of length parts with entries in 0..maxpart and sum total"""
    if parts == 0:
        if total == 0: yield ()
        return
    for first in range(min(total, maxpart), -1, -1):
        if first * parts < total: break
        for rest in partitions(total - first, parts - 1, first):
            yield (first,) + rest

class LP:
    def __init__(self):
        self.rows = []; self.vars = {}; self.ub = {}
    def var(self, name, ub=None):
        self.vars[name] = True
        if ub is not None: self.ub[name] = ub
        return name
    def row(self, name, coef, rel, rhs):
        coef = {v: c for v, c in coef.items() if c}
        if not coef:
            ok = (rel == '=' and rhs == 0) or (rel == '>=' and rhs <= 0) or (rel == '<=' and rhs >= 0)
            if not ok: self.rows.append((name, {}, rel, rhs))
            return
        self.rows.append((name, coef, rel, rhs))
    def text(self):
        if any(not c for _, c, _, _ in self.rows): return None
        used = sorted({v for _, c, _, _ in self.rows for v in c})
        L = ['Minimize', ' obj: 0 ' + used[0], 'Subject To']
        for name, coef, rel, rhs in self.rows:
            L.append(f' {name}: ' + ' '.join(f'{"-" if c < 0 else "+"} {abs(c)} {v}' for v, c in coef.items())
                     + f' {rel} {rhs}')
        L.append('Bounds')
        for v in used:
            L.append(f' 0 <= {v} <= {self.ub[v]}' if v in self.ub else f' {v} >= 0')
        L.append('End')
        return '\n'.join(L) + '\n'

def add(dst, src, mult=1):
    for v, c in src.items(): dst[v] = dst.get(v, 0) + mult * c

def block(lp, pre, q, n, kap, t, ZP, ZYw, ZYb, profiles=True):
    """adds the block to lp; returns the weight marginals (X side, Y side) as dicts weight -> {var: coef}"""
    Kt, Kr = kraw(q, t), kraw(q, n - t)
    Q = q ** kap
    X = [(c, b) for c in range(t + 1) for b in range(n - t + 1) if (c, b) != (0, 0) and (c, b) not in ZP and E(q, t, c) > 0]
    for c, b in X: lp.var(f'{pre}x{c}_{b}')
    Y = {}                      # (c', b) -> {var: coef}
    for b in range(1, n - t + 1):
        if b in ZYb: continue
        if profiles:
            for idx, pi in enumerate(partitions(t, q, min(b, t))):
                if any((t - nl + b) in ZYw for nl in pi): continue
                v = lp.var(f'{pre}f{b}_{idx}')
                for nl in set(pi):
                    Y.setdefault((t - nl, b), {})[v] = pi.count(nl)
        else:
            for c in range(t + 1):
                if c + b >= t and (c + b) not in ZYw:
                    Y.setdefault((c, b), {})[lp.var(f'{pre}y{c}_{b}')] = 1
    for c1 in range(t + 1):
        for b1 in range(n - t + 1):
            coef = {f'{pre}x{c}_{b}': Kt[c1][c] * Kr[b1][b] for (c, b) in X}
            const = Kt[c1][0] * Kr[b1][0]             # x(0,0) = 1
            if b1 == 0: rhs = Q if c1 == 0 else (q - 1) * Q if c1 == t else 0
            else:
                rhs = 0
                add(coef, Y.get((c1, b1), {}), -Q)
            lp.row(f'{pre}m{c1}_{b1}', coef, '=', rhs - const)
    AX, AY = {}, {}
    for c, b in X: AX.setdefault(c + b, {})[f'{pre}x{c}_{b}'] = 1
    for (c, b), e in Y.items(): add(AY.setdefault(c + b, {}), e)
    return AX, AY

def system(q, n, k, d, u, j=None, primal=True, profiles=True, caps=True):
    """LP for an [n,k,d] code with minimum distance exactly d (primal block) and dual distance exactly j
    (dual block); j = None: primal block only"""
    even = q == 2 and d % 2 == 0
    ZA, ZB = excl(q, n, k, d, u, even)
    if j is not None: ZB = ZB | set(range(1, j))
    if os.environ.get('ANCHSYM') == '1':          # lookups for the dual code as in sym.py
        from sym import sym_excl
        ZA, ZB, _ = sym_excl(q, n, k, d, j, u, even)
    lp = LP(); A = B = None
    if j is not None:
        ZA1, ZB1 = excl(q, n - j, k - j + 1, d, u, even)
        ZP = {(c, b) for c in range(j + 1) for b in range(n - j + 1) if (c, b) != (0, 0) and c + b in ZA}
        ZP |= {(0, b) for b in ZA1}
        A, B = block(lp, 'd', q, n, k, j, ZP, ZB, ZB1, profiles)
        if caps:
            for b in range(d, n - j + 1):
                if f'dx0_{b}' in lp.vars: lp.ub[f'dx0_{b}'] = cwb(q, n - j, d, b)
    if primal:
        dr = -(-d // q)
        ZA1, ZB1 = excl(q, n - d, k - 1, dr, u, False)
        ZP = {(c, b) for c in range(d + 1) for b in range(n - d + 1) if (c, b) != (0, 0) and c + b in ZB}
        ZP |= {(0, b) for b in ZB1}
        B2, A2 = block(lp, 'p', q, n, n - k, d, ZP, ZA, ZA1, profiles)
        A2 = dict(A2); A2[d] = dict(A2.get(d, {}))
        if A is None: A, B, extraA = A2, B2, q - 1
        else:
            for w in range(1, n + 1):
                e = dict(A.get(w, {})); add(e, A2.get(w, {}), -1)
                lp.row(f'la{w}', e, '=', (q - 1) if w == d else 0)      # A2 has the constant q-1 at weight d
                e = dict(B.get(w, {})); add(e, B2.get(w, {}), -1)
                lp.row(f'lb{w}', e, '=', -(q - 1) if w == j else 0)        # the dual block has the constant q-1 at weight j
            extraA = 0
    else: extraA = 0
    if caps:
        constB = (q - 1) if j is not None else 0      # dual block: y(j,0) = q-1 is not a variable
        for w in range(d, n + 1):
            if A.get(w): lp.row(f'ca{w}', A[w], '<=', cwb(q, n, d, w) - (extraA if w == d else 0))
        if j is not None:
            for i in range(j, n + 1):
                if B.get(i): lp.row(f'cb{i}', B[i], '<=', cwb(q, n, j, i) - (constB if i == j else 0))
    return lp

def solve(lp, timeout=None):
    text = lp.text()
    if text is None: return 'infeasible'
    with tempfile.TemporaryDirectory() as tmp:
        fn = os.path.join(tmp, 'p.lp')
        open(fn, 'w').write(text)
        try: r = subprocess.run([SOPLEX, '--readmode=1', '--solvemode=2', '-f0', '-o0', '-v3', fn],
                                capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired: return 'timeout'
    st = re.search(r'problem is solved \[([^\]]*)\]', r.stdout)
    status = st.group(1) if st else 'unknown'
    return 'feasible' if status == 'optimal' else status

def branches(q, n, k, d, u):
    even = q == 2 and d % 2 == 0
    ZA, ZB = excl(q, n, k, d, u, even)
    return [j for j in range(1, min(k + 1, u(n, n - k)) + 1) if j not in ZB]

def test(q, n, k, d, u, timeout=None, verbose=False, **opt):
    """no [n,k,d] code with minimum distance exactly d if every branch is infeasible"""
    res = {}
    st = solve(system(q, n, k, d, u, None, **opt), timeout)
    res['primal'] = st
    if verbose: print('  primal', st, flush=True)
    if st == 'infeasible': return 'no code', res
    alive = []
    for j in branches(q, n, k, d, u):
        st = solve(system(q, n, k, d, u, j, primal=False, **opt), timeout)      # dual block alone
        if st == 'infeasible': res[j] = 'infeasible (dual block)'
        else:
            st = solve(system(q, n, k, d, u, j, **opt), timeout)
            res[j] = st
        if verbose: print(f'  dual distance {j}: {st}', flush=True)
        if st != 'infeasible': alive.append(j)
    return ('no code' if not alive else f'open {alive}'), res

if __name__ == '__main__':
    q, n, k, d = map(int, sys.argv[1:5])
    u = ubfun(table(sys.argv[5:], q))
    print(f'[{n},{k},{d}]_{q}', flush=True)
    print(test(q, n, k, d, u, verbose=True)[0])
