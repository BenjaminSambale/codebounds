"""Matrices g in GL(K,q) of prime order p (up to scalars) for the sweep, as block diagonal matrices:
 p = char: unipotent Jordan types with blocks of size <= p;
 p | q - 1: diagonal with eigenvalues p-th roots of unity (multisets up to j -> a*j + b on the exponents);
 p prime to q, e = ord_p(q) > 1: t companion matrices of irreducible factors of x^p - 1 (t*e <= K) plus identity;
 q odd and K even: the blocks of x^2 - c with c a non-square (g^2 = c, not diagonalizable).
Only matrices whose orbit length p allows N = a*p + b with a >= 1 and b at most the number of fixed points that a set
with any R independent points can have in the fixed spaces are printed.  Field encoding as in src/codes.py.
Usage: genmats.py q K R N   -> lines NAME g11 ... gKK"""
import sys, itertools
from math import gcd
q, K, R, N = map(int, sys.argv[1:5])
POLY = {4: (2, 2, [1, 1]), 8: (2, 3, [1, 1, 0]), 9: (3, 2, [1, 0])}
pc, ee, cs = POLY.get(q, (q, 1, []))
dig = lambda a: [(a // pc ** i) % pc for i in range(ee)]
num = lambda d: sum(x % pc * pc ** i for i, x in enumerate(d))
def fmul(a, b):
    x, y, r = dig(a), dig(b), [0] * (2 * ee - 1)
    for i in range(ee):
        for j in range(ee): r[i + j] = (r[i + j] + x[i] * y[j]) % pc
    for t in range(2 * ee - 2, ee - 1, -1):
        c = r[t]; r[t] = 0
        for i, ci in enumerate(cs): r[t - ee + i] = (r[t - ee + i] - c * ci) % pc
    return num(r[:ee])
FA = [[num([(x + y) % pc for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
FM = [[fmul(a, b) for b in range(q)] for a in range(q)]
NEG = [next(b for b in range(q) if FA[a][b] == 0) for a in range(q)]
def mm(A, B):
    n = len(A); C = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k]:
                for j in range(n): C[i][j] = FA[C[i][j]][FM[A[i][k]][B[k][j]]]
    return C
def mpow(A, e):
    n = len(A); Rm = [[1 if i == j else 0 for j in range(n)] for i in range(n)]; B = A
    while e:
        if e & 1: Rm = mm(Rm, B)
        B = mm(B, B); e >>= 1
    return Rm
def ident(n): return [[1 if i == j else 0 for j in range(n)] for i in range(n)]
def block(bl):
    n = sum(len(b) for b in bl); M = [[0] * n for _ in range(n)]; o = 0
    for b in bl:
        for i in range(len(b)):
            for j in range(len(b)): M[o + i][o + j] = b[i][j]
        o += len(b)
    return M
def comp(c):  # companion of x^m + c[m-1] x^{m-1} + ... + c[0]
    m = len(c); C = [[0] * m for _ in range(m)]
    for i in range(1, m): C[i][i - 1] = 1
    for i in range(m): C[i][m - 1] = NEG[c[i]]
    return C
def primes(n): return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** .5) + 1))]
order = {}  # |GL(K,q)| prime divisors
gl = 1
for i in range(1, K + 1): gl *= q ** i - 1
ps = sorted({p for p in primes(200) if gl % p == 0} | {pc})
def capfix(f):  # max points of a set with any R independent in a subspace of dimension f
    return f if f <= R - 1 else N
out = {}
def emit(name, M, p, fixdims):
    cap = sum(capfix(f) for f in fixdims)
    if any(0 <= N - a * p <= cap for a in range(1, N // p + 1)):
        out[name] = M
for p in ps:
    if p == pc:  # unipotent
        def parts(n, mx):
            if n == 0: yield (); return
            for a in range(min(n, mx), 0, -1):
                for r in parts(n - a, a): yield (a,) + r
        for pt in parts(K, p):
            if max(pt) == 1: continue
            M = ident(K); o = 0
            for a in pt:
                for j in range(a - 1): M[o + j][o + j + 1] = 1
                o += a
            emit('u%d_%s' % (p, ''.join(map(str, pt))), M, p, [len(pt)])
        continue
    e = next(s for s in range(1, 200) if (q ** s - 1) % p == 0)
    if e > K: continue
    if e == 1:
        z = next(a for a in range(2, q) if mpow([[a]], p)[0][0] == 1 and a != 1)
        roots = [mpow([[z]], j)[0][0] for j in range(p)]
        seen = set()
        for ex in itertools.combinations_with_replacement(range(p), K):
            if len(set(ex)) < 2: continue
            key = min(tuple(sorted((a * j + b) % p for j in ex)) for a in range(1, p) for b in range(p))
            if key in seen: continue
            seen.add(key)
            from collections import Counter
            emit('d%d_%s' % (p, ''.join(map(str, key))), [[roots[key[i]] if i == j else 0 for j in range(K)] for i in range(K)], p, list(Counter(key).values()))
    else:
        # an element g0 of order p in GL(e,q): a power of a random matrix; it is one irreducible block (e minimal)
        import random
        random.seed(p * 1000 + q)
        glo = 1
        for i2 in range(1, e + 1): glo *= q ** i2 - 1
        m = glo; vp = 0
        while m % p == 0: m //= p; vp += 1
        g0 = None
        for _ in range(2000):
            B = [[random.randrange(q) for _ in range(e)] for _ in range(e)]
            A = mpow(B, m)
            if A == ident(e) or mpow(A, p ** vp) != ident(e): continue  # trivial, or B singular
            while mpow(A, p) != ident(e): A = mpow(A, p)
            if A != ident(e): g0 = A; break
        if g0 is None: continue
        cos = sorted({min(k * q ** s2 % p for s2 in range(e)) for k in range(1, p)})
        cidx = lambda k: min(k * q ** s2 % p for s2 in range(e))
        for t in range(1, K // e + 1):
            seen = set()
            for combo in itertools.combinations_with_replacement(cos, t):
                key = min(tuple(sorted(cidx(a * k % p) for k in combo)) for a in range(1, p))
                if key in seen: continue
                seen.add(key)
                M = block([mpow(g0, k) for k in key] + [[[1]]] * (K - t * e))
                emit('c%d_%s' % (p, '-'.join(map(str, key))), M, p, [K - t * e] if K > t * e else [])
if pc != 2:  # involutions over odd q with g^2 a non-square scalar (the diagonal ones are among d2_*)
    if K % 2 == 0:
        sq = {FM[a][a] for a in range(1, q)}
        c = next(a for a in range(1, q) if a not in sq)
        emit('n2', block([comp([NEG[c], 0])] * (K // 2)), 2, [])
for k, M in out.items(): print(k, ' '.join(str(x) for r in M for x in r))
