"""Tables for the exhaustive search of quasi-cyclic (lam = 1) or quasi-twisted (lam = 2) ternary [33,18] codes of
index 3 with blocks of length 11.  R = F_3[x]/(x^11 - lam) = F_3 x F_243 x F_243 (idempotents th0, th1, th2).

Output (stdout): lam, th0, th1, th2 as 11-trit vectors; the 12 normalizing values for C_1 (0 and one
representative of each coset of H = <-x th1> in (th1 R)^*); the 243 elements of th2 R.
"""
import sys
from itertools import product

lam = int(sys.argv[1])
m = 11

def mul(a, b):
    """product in F_3[x]/(x^11 - lam), polynomials as lists of length 11"""
    c = [0] * m
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    k = i + j
                    if k >= m: c[k - m] = (c[k - m] + lam * x * y) % 3
                    else: c[k] = (c[k] + x * y) % 3
    return c

def pdivmod(a, b):
    """division of ordinary polynomials over F_3 (lists, low degree first)"""
    a = a[:]; q = [0] * max(1, len(a) - len(b) + 1)
    inv = 1 if b[-1] == 1 else 2
    while len(a) >= len(b) and any(a):
        if a[-1] == 0: a.pop(); continue
        d = len(a) - len(b); f = (a[-1] * inv) % 3; q[d] = f
        for i, y in enumerate(b): a[i + d] = (a[i + d] - f * y) % 3
        a.pop()
    while a and a[-1] == 0: a.pop()
    return q, a

def pmul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): c[i + j] = (c[i + j] + x * y) % 3
    return c

X = [(-lam) % 3] + [0] * 10 + [1]           # x^11 - lam
r0 = 1 if lam == 1 else 2                   # root of x^11 = lam in F_3
f0 = [(-r0) % 3, 1]
rest, rr = pdivmod(X, f0); assert not rr
quint = []
for c in product(range(3), repeat=5):
    f = list(c) + [1]
    q, r = pdivmod(rest, f)
    if not r: quint.append(f)
assert len(quint) == 2, quint
factors = [f0] + quint

def idempotent(f):
    g, r = pdivmod(X, f); assert not r
    # find h with g*h = 1 mod f, then theta = g*h mod X
    deg = len(f) - 1
    for c in product(range(3), repeat=deg):
        h = list(c)
        _, r = pdivmod(pmul(g, h), f)
        if r == [1]:
            t = pmul(g, h)
            _, t = pdivmod(t, X)
            return (t + [0] * m)[:m]
    raise ValueError

th = [idempotent(f) for f in factors]
for t in th: assert mul(t, t) == t
assert [sum(x) % 3 for x in zip(*th)] == [1] + [0] * 10

def elements(t):
    """the 243 elements of t R as combinations of t x^j, j < 5"""
    basis = []
    xj = [1] + [0] * 10
    for j in range(5):
        basis.append(mul(t, xj)); xj = mul(xj, [0, 1] + [0] * 9)
    out = []
    for c in product(range(3), repeat=5):
        v = [0] * m
        for cj, b in zip(c, basis):
            if cj: v = [(a + cj * y) % 3 for a, y in zip(v, b)]
        out.append(v)
    assert len({tuple(v) for v in out}) == 243
    return out

E1, E2 = elements(th[1]), elements(th[2])
# H = { +-x^j th1 }
xpow = [[1] + [0] * 10]
for j in range(1, 22): xpow.append(mul(xpow[-1], [0, 1] + [0] * 9))
H = {tuple(mul(th[1], p)) for p in xpow} | {tuple(mul(th[1], [(2 * a) % 3 for a in p])) for p in xpow}
assert len(H) == 22
nonzero = [v for v in E1 if any(v)]
seen, reps = set(), []
for v in nonzero:
    if tuple(v) in seen: continue
    reps.append(v)
    for h in H: seen.add(tuple(mul(list(h), v)))
assert len(reps) == 11
print(lam)
for t in th: print(''.join(map(str, t)))
print(''.join(map(str, [0] * m)))
for v in reps: print(''.join(map(str, v)))
for v in E2: print(''.join(map(str, v)))
