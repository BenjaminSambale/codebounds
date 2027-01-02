"""Codes found here (lower bounds better than codetables.de), stored with a parity check matrix in
paper/search*/codes.json as {"q", "n", "k", "d", "parity_check": [rows as digit strings]}, and codes from the
literature in data/codes_literature.json in the same format with the reference key "ref" (data/references.tsv) and
the origin of the matrix "source". A binary code with large redundancy is stored by a generator matrix instead
("generator": [k rows as digit strings]). For q = p^e with e > 1
the digit a stands for the field element sum_i a_i x^i, where a = sum_i a_i p^i, in F_p[x]/(f) with f = x^2 + x + 1
(q = 4), x^3 + x + 1 (q = 8) and x^2 + 1 (q = 9).

check(c) verifies that the parity check matrix has rank n - k and that the code has minimum distance d: the weight
distribution of the code is computed from that of the dual code (all q^(n-k) words) by the MacWilliams identities.
For a generator matrix, the Brouwer-Zimmermann program src/mindist.c checks that the k rows are linearly independent,
that no nonzero codeword has weight < d and that a codeword of weight d occurs; it has to be compiled first:
gcc -O3 -march=native -fopenmp -o src/mindist src/mindist.c
Usage: python3 src/codes.py   checks all stored codes."""
import glob, json, os, re, subprocess, tempfile
from itertools import product
from math import comb

POLY = {4: (2, 2, [1, 1]), 8: (2, 3, [1, 1, 0]), 9: (3, 2, [1, 0])}

def field(q):
    """addition and multiplication tables of F_q"""
    p, e, cs = POLY.get(q, (q, 1, []))
    dig = lambda a: [(a // p ** i) % p for i in range(e)]
    num = lambda d: sum(x % p * p ** i for i, x in enumerate(d))
    def mul(a, b):
        x, y, r = dig(a), dig(b), [0] * (2 * e - 1)
        for i in range(e):
            for j in range(e): r[i + j] = (r[i + j] + x[i] * y[j]) % p
        for t in range(2 * e - 2, e - 1, -1):
            c = r[t]; r[t] = 0
            for i, ci in enumerate(cs): r[t - e + i] = (r[t - e + i] - c * ci) % p
        return num(r[:e])
    FA = [[num([(x + y) % p for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
    FM = [[mul(a, b) for b in range(q)] for a in range(q)]
    return FA, FM

def rank(M, q):
    FA, FM = field(q)
    neg = [next(b for b in range(q) if FA[a][b] == 0) for a in range(q)]
    inv = [0] + [next(b for b in range(1, q) if FM[a][b] == 1) for a in range(1, q)]
    M = [r[:] for r in M]; rk = 0
    for c in range(len(M[0])):
        i0 = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if i0 is None: continue
        M[rk], M[i0] = M[i0], M[rk]; iv = inv[M[rk][c]]; M[rk] = [FM[x][iv] for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c]; M[i] = [FA[x][neg[FM[f][y]]] for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk

def weight_distribution(c):
    p, n = c['q'], c['n']
    H = [[int(x) for x in row] for row in c['parity_check']]
    assert all(len(row) == n for row in H) and len(H) == n - c['k'] and rank(H, p) == n - c['k']
    FA, FM = field(p)
    B = [0] * (n + 1)
    for co in product(range(p), repeat=len(H)):
        w = 0
        for i in range(n):
            s = 0
            for a, h in zip(co, H):
                if a: s = FA[s][FM[a][h[i]]]
            w += s != 0
        B[w] += 1
    K = lambda j, w: sum((-1) ** i * (p - 1) ** (j - i) * comb(w, i) * comb(n - w, j - i) for i in range(j + 1))
    A = [sum(B[w] * K(j, w) for w in range(n + 1)) for j in range(n + 1)]
    assert all(a % p ** len(H) == 0 for a in A)
    return [a // p ** len(H) for a in A]

MINDIST = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mindist')

def check_generator(c):
    if c['q'] != 2 or len(c['generator']) != c['k'] or any(len(r) != c['n'] for r in c['generator']):
        raise SystemExit(f'code [{c["n"]},{c["k"]},{c["d"]}]_{c["q"]}: malformed generator matrix')
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as fh:
        fh.write('\n'.join(c['generator']) + '\n')
    try:
        out = subprocess.run([MINDIST, fh.name, str(c['d'])], capture_output=True, text=True)
    finally:
        os.unlink(fh.name)
    m = re.search(r'RESULT: minimum distance >= (\d+) \(lightest word found: (\d+)\)', out.stdout)
    if out.returncode != 0 or not m or int(m.group(1)) != c['d'] or int(m.group(2)) != c['d']:
        raise SystemExit(f'code [{c["n"]},{c["k"]},{c["d"]}]_{c["q"]}: src/mindist says {(out.stdout + out.stderr).strip()[-300:]}')

def check(c):
    """returns the weight distribution (parity check matrix) or None (generator matrix)"""
    if 'generator' in c:
        return check_generator(c)
    A = weight_distribution(c)
    d = next(w for w in range(1, c['n'] + 1) if A[w])
    if d != c['d']:
        raise SystemExit(f'code [{c["n"]},{c["k"]},{c["d"]}]_{c["q"]}: minimum distance {d}')
    return A

def load(q=None):
    out = []
    for fn in sorted(glob.glob('paper/search*/codes.json')) + ['data/codes_literature.json']:
        for c in json.load(open(fn)):
            if q is None or c['q'] == q:
                out.append(dict(c, file=fn))
    return out

if __name__ == '__main__':
    for c in load():
        A = check(c)
        what = 'minimum distance checked by src/mindist' if A is None else f'A_{c["d"]} = {A[c["d"]]}'
        print(f'[{c["n"]},{c["k"]},{c["d"]}]_{c["q"]} ({c["file"]}): {what}')
