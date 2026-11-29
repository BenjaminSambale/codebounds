"""Propagate lower and upper bounds on d_q(n,k) by elementary constructions.

Usage: python3 propagate.py TABLE FACTS OUT_BOUNDS OUT_CHANGES [OVERRIDES]

TABLE      lines "q n k lb ub" (snapshot of codetables.de)
FACTS      lines "N q n k d source" (no [n,k,d]_q code) or "E q n k d source" ([n,k,d]_q code exists)
OVERRIDES  lines "q n k ub": replace an upper bound of TABLE (entries whose displayed bound is unjustified)

Upper bound for q = 2: the Johnson bound sharpened by Brouwer and Tolhuizen (johnson.py).
Upper bound rules (an [n,k,d]_q code C gives):
  zero     [n+1,k,d]          append a zero coordinate
  subcode  [n,k-1,>=d]
  shorten  [n-1,k-1,>=d]
  puncture [n-1,k,>=d-1]
  parity   [n+1,k,d+1]        q = 2, d odd
  residual [n-d,k-1,>=ceil(d/q)]
  Y1       [n-w,k-w+1,>=d]    w = minimum distance of the dual code, w <= ub(n,n-k) <= k
"""
import sys

def load_table(fn):
    L, U, q = {}, {}, None
    for line in open(fn):
        a = list(map(int, line.split()))
        q = a[0]; L[(a[1], a[2])] = a[3]; U[(a[1], a[2])] = a[4]
    return q, L, U

def closure(q, L, U, facts):
    L, U = dict(L), dict(U)
    why_u, why_l = {}, {}
    for typ, n, k, d, src in facts:
        if (n, k) not in U:
            continue
        if typ == 'N' and U[(n, k)] > d - 1:
            U[(n, k)] = d - 1; why_u[(n, k)] = ('fact', src, None)
        if typ == 'E' and L[(n, k)] < d:
            L[(n, k)] = d; why_l[(n, k)] = ('fact', src, None)
    if q == 2:
        from johnson import johnson_ub
        for (n, k) in U:
            j = johnson_ub(n, k)
            if j is not None and U[(n, k)] > j:
                U[(n, k)] = j; why_u[(n, k)] = ('johnson', None, None)

    def u(n, k):
        if k == 0: return n
        if n < k: return -1
        return U.get((n, k), n - k + 1)

    keys = sorted(U)
    changed = True
    while changed:
        changed = False
        for (n, k) in keys:
            cur = U[(n, k)]; new, why = cur, None
            def cand(val, rule, par):
                nonlocal new, why
                if val is not None and val < new:
                    new, why = val, (rule, None, par)
            cand(U.get((n + 1, k)), 'zero', (n + 1, k))
            cand(U.get((n, k - 1)), 'subcode', (n, k - 1))
            cand(U.get((n - 1, k - 1)), 'shorten', (n - 1, k - 1))
            v = U.get((n - 1, k)); cand(None if v is None else v + 1, 'puncture', (n - 1, k))
            v = U.get((n + 1, k))
            if q == 2 and v is not None and v % 2 == 1: cand(v - 1, 'parity', (n + 1, k))
            if k >= 2:
                for d in range(1, new + 1):
                    if u(n - d, k - 1) < -(-d // q):
                        cand(d - 1, 'residual', (n - d, k - 1)); break
            if k < n and new >= 1:
                ud = U.get((n, n - k))
                if ud is not None and ud <= k:
                    cand(max(u(n - w, k - w + 1) for w in range(1, ud + 1)), 'Y1', (n, n - k))
            if new < cur:
                U[(n, k)] = new; why_u[(n, k)] = why; changed = True
            cur = L[(n, k)]; new, why = cur, None
            for (m, j, rule) in ((n - 1, k, 'zero'), (n, k + 1, 'subcode'), (n + 1, k + 1, 'shorten')):
                v = L.get((m, j))
                if v is not None and v > new: new, why = v, (rule, None, (m, j))
            v = L.get((n + 1, k))
            if v is not None and v - 1 > new: new, why = v - 1, ('puncture', None, (n + 1, k))
            v = L.get((n - 1, k))
            if q == 2 and v is not None and v % 2 == 1 and v + 1 > new: new, why = v + 1, ('parity', None, (n - 1, k))
            if new > cur:
                L[(n, k)] = new; why_l[(n, k)] = why; changed = True
    return L, U, why_u, why_l

if __name__ == '__main__':
    q, L0, U0 = load_table(sys.argv[1])
    if len(sys.argv) > 5:
        for line in open(sys.argv[5]):
            a = list(map(int, line.split()))
            if a and a[0] == q: U0[(a[1], a[2])] = a[3]
    facts = []
    for line in open(sys.argv[2]):
        f = line.split()
        if len(f) < 5 or int(f[1]) != q: continue
        facts.append((f[0], int(f[2]), int(f[3]), int(f[4]), f[5] if len(f) > 5 else '-'))
    L, U, wu, wl = closure(q, L0, U0, facts)
    bad = [x for x in U if U[x] < L[x]]
    if bad:
        sys.exit(f'contradiction at {sorted(bad)[:10]}')
    with open(sys.argv[3], 'w') as fh:
        for (n, k) in sorted(U):
            fh.write(f'{q} {n} {k} {L[(n, k)]} {U[(n, k)]}\n')
    with open(sys.argv[4], 'w') as fh:
        for (n, k) in sorted(U, key=lambda x: (x[1], x[0])):
            for side, old, newv, why in (('ub', U0[(n, k)], U[(n, k)], wu.get((n, k))), ('lb', L0[(n, k)], L[(n, k)], wl.get((n, k)))):
                if old != newv:
                    rule, src, par = why
                    ref = src if rule == 'fact' else f'{par[0]},{par[1]}'
                    fh.write(f'{q} {n} {k} {side} {old} {newv} {rule} {ref}\n')
