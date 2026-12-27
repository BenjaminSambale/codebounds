"""Data export and verification for the search of amds.py over an arbitrary finite field F_q (q = p^e).

Field elements are the integers 0..q-1 (coefficient vectors in base p of polynomials modulo a fixed irreducible
polynomial). Syndromes in F_q^r are integers in base q. The setting is that of amds.py: C has a dual word u of
weight t with support T, the words vanishing on T form the MDS code D with generator columns PTS, C restricted to T
is u^perp (u scaled to (1,...,1)), and C has minimum distance >= DT iff wt(y) + cw(sum y_i s_i) >= DT for all nonzero
y with sum y_i = 0. The symmetry group is the stabilizer of the point set PTS in PGL(kD,q) together with the
scalars; s_2 runs over orbit representatives on the syndromes with cw >= DT - 2.

Usage: EXPORT=FILE python3 amdsq.py CASE.json      writes the data for amdsc2 (with the field tables)
       VERIFY="s2 ... st" python3 amdsq.py CASE.json   builds the code and checks its minimum distance twice
                                                    (columns of a parity check matrix; MacWilliams identities)
CASE.json: {"q": q, "t": t, "DT": DT, "PTS": [[...], ...]}"""
import sys, os, json
from itertools import combinations, permutations, product
from math import comb
import numpy as np

P = json.load(open(sys.argv[1])); q, t, DT = P['q'], P['t'], P['DT']
IRR = {2: (2, 1, []), 3: (3, 1, []), 4: (2, 2, [1, 1]), 5: (5, 1, []), 7: (7, 1, []), 8: (2, 3, [1, 1, 0]),
       9: (3, 2, [1, 0])}            # p, e, and x^e = -(c_0 + c_1 x + ...) given by the list c (x^2+x+1, x^3+x+1, x^2+1)
p, e, cs = IRR[q]
def digits(a): return [(a // p ** i) % p for i in range(e)]
def fromdig(d): return sum(int(x) % p * p ** i for i, x in enumerate(d))
FA = np.array([[fromdig([(x + y) % p for x, y in zip(digits(a), digits(b))]) for b in range(q)] for a in range(q)])
def pmul(a, b):
    x, y = digits(a), digits(b); r = [0] * (2 * e - 1)
    for i in range(e):
        for j in range(e): r[i + j] = (r[i + j] + x[i] * y[j]) % p
    for d in range(2 * e - 2, e - 1, -1):       # reduce x^d = x^(d-e) * x^e
        c = r[d]; r[d] = 0
        for i, ci in enumerate(cs): r[d - e + i] = (r[d - e + i] - c * ci) % p
    return fromdig(r[:e])
FM = np.array([[pmul(a, b) for b in range(q)] for a in range(q)])
FN = np.array([next(b for b in range(q) if FA[a, b] == 0) for a in range(q)])
FI = np.array([0] + [next(b for b in range(q) if FM[a, b] == 1) for a in range(1, q)])
assert all(FM[a, FI[a]] == 1 for a in range(1, q))
assert all(FM[a, FA[b, c]] == FA[FM[a, b], FM[a, c]] for a in range(q) for b in range(q) for c in range(q))

def vadd(u, v): return FA[u, v]
def smul(a, v): return FM[a, v]
def rref(M):
    M = np.array(M, dtype=np.int64) % q if len(M) else np.zeros((0, 0), dtype=np.int64)
    M = M.copy(); piv = []; r = 0
    for c in range(M.shape[1] if M.size else 0):
        rows = [i for i in range(r, M.shape[0]) if M[i, c]]
        if not rows: continue
        i0 = rows[0]; M[[r, i0]] = M[[i0, r]]; M[r] = smul(FI[M[r, c]], M[r])
        for i in range(M.shape[0]):
            if i != r and M[i, c]: M[i] = vadd(M[i], smul(FN[M[i, c]], M[r]))
        piv.append(c); r += 1
    return M[:r], piv
def rank(M): return len(rref(M)[1])
def nullspace(M):
    R, piv = rref(M); n_ = np.array(M).shape[1]; B = []
    for f in [c for c in range(n_) if c not in piv]:
        v = np.zeros(n_, dtype=np.int64); v[f] = 1
        for i, c in enumerate(piv): v[c] = FN[R[i, f]]
        B.append(v)
    return np.array(B, dtype=np.int64)
def matvec(A, v):
    out = np.zeros(A.shape[0], dtype=np.int64)
    for j in range(A.shape[1]): out = FA[out, FM[A[:, j], v[j]]]
    return out

PTS = [np.array(v, dtype=np.int64) for v in P['PTS']]
G = np.array(PTS, dtype=np.int64).T; kD, m = G.shape
assert rank(G) == kD
H = nullspace(G); r = m - kD
for g in G:
    for h in H:
        acc = 0
        for x, y in zip(g, h): acc = FA[acc, FM[x, y]]
        assert acc == 0
N = q ** r; pw = q ** np.arange(r)
Dg = (np.arange(N)[:, None] // pw) % q
def toint(d): return (d * pw).sum(-1)

colint = np.array([int(toint(smul(a, H[:, i]))) for i in range(m) for a in range(1, q)])
cw = np.full(N, -1, dtype=np.int64); cw[0] = 0; front = np.array([0]); w = 0
while len(front):
    w += 1
    nxt = toint(FA[Dg[front][:, None, :], Dg[colint][None, :, :]]).ravel()
    nxt = np.unique(nxt); nxt = nxt[cw[nxt] < 0]; cw[nxt] = w; front = nxt
assert (cw >= 0).all()
print(f'D = [{m},{kD}]_{q}, cosets {N}, coset weight distribution', {int(k): int((cw == k).sum()) for k in range(cw.max() + 1)}, flush=True)

# coset representatives (H X^T = s)
for S in combinations(range(m), r):
    M = H[:, S]
    if rank(M) < r: continue
    R, piv = rref(np.concatenate([M, np.eye(r, dtype=np.int64)], axis=1))
    Minv = R[:, r:]
    X = np.zeros((N, m), dtype=np.int64)
    Y = np.zeros((N, r), dtype=np.int64)
    for j in range(r): Y = FA[Y, FM[Dg[:, j][:, None], Minv[:, j][None, :]]]
    X[:, list(S)] = Y
    break
HX = np.zeros((N, r), dtype=np.int64)
for i in range(m): HX = FA[HX, FM[X[:, i][:, None], H[:, i][None, :]]]
assert (toint(HX) == np.arange(N)).all()

def norm(v):
    f = next(int(x) for x in v if x); return tuple(int(x) for x in smul(FI[f], np.array(v)))
Sn = {norm(v) for v in PTS}
def matinv(B):
    R, piv = rref(np.concatenate([np.array(B), np.eye(kD, dtype=np.int64)], axis=1)); assert piv == list(range(kD))
    return R[:, kD:]
def matmul(A, B): return np.array([matvec(A, B[:, j]) for j in range(B.shape[1])]).T
def to_frame(tup):
    MP = np.array(tup[:kD], dtype=np.int64).T; Mi = matinv(MP); b = matvec(Mi, np.array(tup[kD]))
    assert all(b)
    return np.array([smul(FI[b[i]], Mi[i]) for i in range(kD)])
def stabilizer():
    BF = to_frame(PTS[:kD + 1]); out = []
    for tup in permutations(range(m), kD + 1):
        A = matmul(matinv(to_frame([PTS[i] for i in tup])), BF)
        if all(norm(matvec(A, v)) in Sn for v in PTS): out.append(A)
    return out
def monomial(A):
    pi, lam = [], []
    for v in PTS:
        w_ = matvec(A, v)
        hit = [(j, l) for j, u in enumerate(PTS) for l in range(1, q) if (smul(l, u) == w_).all()]
        assert len(hit) == 1
        pi.append(hit[0][0]); lam.append(hit[0][1])
    return pi, lam
def synperm(A):
    pi, lam = monomial(A); Y = np.zeros_like(X)
    for i in range(m): Y[:, pi[i]] = FM[FI[lam[i]], X[:, i]]
    HY = np.zeros((N, r), dtype=np.int64)
    for i in range(m): HY = FA[HY, FM[Y[:, i][:, None], H[:, i][None, :]]]
    return toint(HY)
GENS = stabilizer()
def order(a):
    x, k_ = a, 1
    while x != 1: x = FM[x, a]; k_ += 1
    return k_
prim = next(a for a in range(1, q) if order(a) == q - 1)
GENS = GENS + [np.eye(kD, dtype=np.int64) * prim]
print(f'stabilizer: {len(GENS) - 1} projectivities, plus the scalar {prim}', flush=True)
gens = [synperm(A) for A in GENS]
for g in gens: assert len(set(g.tolist())) == N and (cw[g] == cw).all()
V = np.nonzero(cw >= DT - 2)[0]
orb = -np.ones(N, dtype=np.int64); reps = []
for v in V:
    if orb[v] >= 0: continue
    orb[v] = len(reps); reps.append(int(v)); stack = [int(v)]
    while stack:
        x = stack.pop()
        for g in gens:
            y = int(g[x])
            if orb[y] < 0: orb[y] = orb[v]; stack.append(y)
print(f'{len(V)} syndromes with cw >= {DT - 2}, {len(reps)} orbits, sizes', np.bincount(orb[V]).tolist() if len(V) else [], flush=True)

if os.environ.get('EXPORT'):
    with open(os.environ['EXPORT'], 'w') as fo:
        fo.write(f'{q} {r} {t} {DT}\n{len(reps)} ' + ' '.join(map(str, reps)) + f'\n{len(V)} ' + ' '.join(map(str, V.tolist())) + '\n')
        fo.write(' '.join(map(str, cw.tolist())) + '\n')
        fo.write('FIELD\n' + ' '.join(map(str, FA.ravel().tolist())) + '\n' + ' '.join(map(str, FM.ravel().tolist())) + '\n')
    print('exported to', os.environ['EXPORT'])

if os.environ.get('VERIFY'):
    S = [0] + [int(x) for x in os.environ['VERIFY'].split()]; rows = []
    for i in range(1, t):
        y = np.zeros(t, dtype=np.int64); y[i] = 1; y[0] = FN[1]
        rows.append(np.concatenate([y, X[S[i]]]))
    for g in G: rows.append(np.concatenate([np.zeros(t, dtype=np.int64), g]))
    Gc = np.array(rows); n_ = t + m; k_ = rank(Gc); Hc = nullspace(Gc)
    d = next(dd for dd in range(1, n_ + 2) if any(rank(Hc[:, list(c)]) < dd for c in combinations(range(n_), dd)))
    # MacWilliams: weight distribution of the dual code by enumeration
    Bw = np.zeros(n_ + 1, dtype=object); nh = Hc.shape[0]
    co = np.array(list(product(range(q), repeat=nh)), dtype=np.int64)
    for i in range(0, len(co), 200000):
        c = co[i:i + 200000]; W = np.zeros((len(c), n_), dtype=np.int64)
        for j in range(nh): W = FA[W, FM[c[:, j][:, None], Hc[j][None, :]]]
        for wt, cnt in zip(*np.unique((W != 0).sum(1), return_counts=True)): Bw[wt] += int(cnt)
    K = lambda j, w: sum((-1) ** i * (q - 1) ** (j - i) * comb(w, i) * comb(n_ - w, j - i) for i in range(j + 1))
    A = [sum(int(Bw[w]) * K(j, w) for w in range(n_ + 1)) for j in range(n_ + 1)]
    assert all(a % q ** nh == 0 for a in A); A = [a // q ** nh for a in A]
    dmw = next(w for w in range(1, n_ + 1) if A[w])
    print(f'code [{n_},{k_},{d}]_{q} (columns), MacWilliams d = {dmw}, A_d = {A[dmw]}',
          'rows', [''.join(map(str, row)) for row in Gc], 'parity check', [''.join(map(str, row)) for row in Hc])
