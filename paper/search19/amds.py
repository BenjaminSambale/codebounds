"""Exhaustive search for [n,k,DT]_p codes C (p prime) with a dual word u of weight t whose support T carries the
full zero-sum code, generalizing paper/search15/search15.py.

Setting: the words of C vanishing on T form an MDS code D (given by its generator columns PTS in F_p^kD) on the
m = n - t other coordinates, and C restricted to T is u^perp = zero-sum code (after scaling u to (1,...,1)).
Then C = {(y, x) : sum y_i = 0, H x = sum y_i s_i} with syndromes s_1 = 0, s_2, ..., s_t in F_p^r (r = m - kD,
H a parity check matrix of D), and C has minimum distance >= DT iff for all nonzero zero-sum y:
    wt(y) + cw(sum y_i s_i) >= DT,     cw = smallest weight in the coset of D.
With y = (-sum z, z), z the coefficients of s_2..s_t: wt(y) = wt(z) + [sum z != 0].
Symmetry: the matrices GENS (acting on F_p^kD and permuting the points PTS up to scalars) act on D by monomial
maps, hence on the syndromes; s_2 runs over orbit representatives on the syndromes with cw >= DT - 2, and
s_3 < ... < s_t (as integers). The search checks the condition for every y supported on {1} and the indices
chosen so far, so every solution is a code with minimum distance >= DT (verified again below).

Usage: python3 amds.py CASE LO HI      (CASE a key of CASES; orbit representatives LO..HI-1; LO=HI=0 only prints
the coset weight distribution and the orbits). Environment: MAXSOL (stop after that many solutions, 0 = all);
EXPORT=FILE writes p, r, t, DT, the orbit representatives, the candidate syndromes and the coset weights to FILE for
amdsc.c and exits; VERIFY="s2 ... st" builds the code from these syndromes and prints its dimension and minimum
distance.
"""
import sys, os, time, json
from itertools import permutations
from itertools import combinations
import numpy as np

def sym2(g, p):
    a, b, c, d = g[0][0], g[0][1], g[1][0], g[1][1]
    return [[a * a % p, 2 * a * b % p, b * b % p], [a * c % p, (a * d + b * c) % p, b * d % p], [c * c % p, 2 * c * d % p, d * d % p]]

CASES = {
    # [15,8,7]_7, dual distance 7: D = [8,2,7]_7 (all points of PG(1,7)); test case (search15.py)
    '15_8_7': dict(p=7, t=7, DT=7, PTS=[[1, i] for i in range(7)] + [[0, 1]], GENS=[[[3, 0], [0, 1]], [[6, 1], [6, 0]]]),
    '15_8_6': dict(p=7, t=7, DT=6, PTS=[[1, i] for i in range(7)] + [[0, 1]], GENS=[[[3, 0], [0, 1]], [[6, 1], [6, 0]]]),
    # [16,10,6]_7, dual distance 9: D = [7,2,6]_7 (the points of PG(1,7) other than (0:1))
    '16_10_6_j9': dict(p=7, t=9, DT=6, PTS=[[1, i] for i in range(7)], GENS=[[[3, 0], [0, 1]], [[1, 0], [0, 3]], [[1, 0], [1, 1]]]),
    '16_10_5_j9': dict(p=7, t=9, DT=5, PTS=[[1, i] for i in range(7)], GENS=[[[3, 0], [0, 1]], [[1, 0], [0, 3]], [[1, 0], [1, 1]]]),
    # [16,10,6]_7, dual distance 8: D = [8,3,6]_7, an oval of PG(2,7), hence a conic (x^2 : xy : y^2)
    '16_10_6_j8': dict(p=7, t=8, DT=6, PTS=[[1, i, i * i % 7] for i in range(7)] + [[0, 0, 1]],
                       GENS=[sym2([[3, 0], [0, 1]], 7), sym2([[6, 1], [6, 0]], 7), [[3, 0, 0], [0, 3, 0], [0, 0, 3]]]),
    '16_10_5_j8': dict(p=7, t=8, DT=5, PTS=[[1, i, i * i % 7] for i in range(7)] + [[0, 0, 1]],
                       GENS=[sym2([[3, 0], [0, 1]], 7), sym2([[6, 1], [6, 0]], 7), [[3, 0, 0], [0, 3, 0], [0, 0, 3]]]),
}

case = sys.argv[1]
P = json.load(open(case)) if case.endswith('.json') else CASES[case]   # JSON: p, t, DT, PTS, optionally GENS
p, t, DT = P['p'], P['t'], P['DT']
PTS = [np.array(v, dtype=np.int64) for v in P['PTS']]
G = np.array(PTS, dtype=np.int64).T % p          # kD x m generator matrix of D
kD, m = G.shape
inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]

def rref(M):
    M = [[int(x) % p for x in r] for r in M]; piv = []; r = 0
    for c in range(len(M[0])):
        q = next((i for i in range(r, len(M)) if M[i][c]), None)
        if q is None: continue
        M[r], M[q] = M[q], M[r]; iv = inv[M[r][c]]; M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    return M[:r], piv

def rank(M): return len(rref(M)[1])

def nullspace(M):
    R, piv = rref(M); n_ = len(M[0]); B = []
    for f in [c for c in range(n_) if c not in piv]:
        v = [0] * n_; v[f] = 1
        for i, c in enumerate(piv): v[c] = (-R[i][f]) % p
        B.append(v)
    return np.array(B, dtype=np.int64)

assert rank(G) == kD
H = nullspace(G); r = m - kD
assert H.shape == (r, m) and not ((G @ H.T) % p).any()
N = p ** r; pw = p ** np.arange(r)
Dg = (np.arange(N)[:, None] // pw) % p              # digits of all syndromes
def toint(digs): return (digs * pw).sum(-1)

# coset weights by breadth-first search
colint = np.array([int(((H[:, i] * a % p) * pw).sum()) for i in range(m) for a in range(1, p)])
cw = np.full(N, -1, dtype=np.int64); cw[0] = 0; front = np.array([0]); w = 0
while len(front):
    w += 1
    nxt = toint((Dg[front][:, None, :] + Dg[colint][None, :, :]) % p).ravel()
    nxt = np.unique(nxt); nxt = nxt[cw[nxt] < 0]; cw[nxt] = w; front = nxt
assert (cw >= 0).all()
print(case, f'D = [{m},{kD}]_{p}, cosets {N}, coset weight distribution',
      {int(k): int((cw == k).sum()) for k in range(cw.max() + 1)}, flush=True)

# coset representatives: x supported on r coordinates where H is invertible
X = None
for S in combinations(range(m), r):
    M = H[:, S] % p
    if rank(M) < r: continue
    A, _ = rref(np.concatenate([M, np.eye(r, dtype=np.int64)], axis=1))
    Minv = np.array([row[r:] for row in A], dtype=np.int64)
    X = np.zeros((N, m), dtype=np.int64); X[:, list(S)] = (Dg @ Minv.T) % p
    break
assert (toint((X @ H.T) % p) == np.arange(N)).all()

def monomial(A):
    """A PTS_i = lam_i PTS_pi(i); the codeword map c'_pi(i) = c_i / lam_i preserves D"""
    A = np.array(A, dtype=np.int64); pi, lam = [], []
    for v in PTS:
        w_ = (A @ v) % p; hit = [(j, l) for j, u in enumerate(PTS) for l in range(1, p) if ((l * u) % p == w_).all()]
        assert len(hit) == 1, 'generator does not preserve the point set'
        pi.append(hit[0][0]); lam.append(hit[0][1])
    return pi, lam
def synperm(A):
    pi, lam = monomial(A)
    Y = np.zeros_like(X)
    for i in range(m): Y[:, pi[i]] = (X[:, i] * inv[lam[i]]) % p
    return toint((Y @ H.T) % p)
def matinv(B):
    R, piv = rref(np.concatenate([np.array(B) % p, np.eye(kD, dtype=np.int64)], axis=1))
    assert piv == list(range(kD))
    return np.array([row[kD:] for row in R], dtype=np.int64)
def to_frame(tup):
    """B with B tup_i ~ e_i (i < kD) and B tup_kD ~ (1,...,1)"""
    MP = np.array(tup[:kD], dtype=np.int64).T % p
    Mi = matinv(MP); b = (Mi @ np.array(tup[kD])) % p
    assert all(b)
    return (np.diag([inv[int(x)] for x in b]) @ Mi) % p
def stabilizer():
    """all A in GL(kD,p), up to scalars, mapping the point set PTS to itself (PTS is an arc: every kD+1 points
    are in general position, so A is determined by the images of the first kD+1 points)"""
    BF = to_frame(PTS[:kD + 1]); S_ = {tuple(int(x) for x in v) for v in PTS}; out = []
    norm = lambda w: tuple(int(x) * inv[int(next(y for y in w if y))] % p for x in w)
    Sn = {norm(v) for v in PTS}
    for tup in permutations(range(m), kD + 1):
        A = (matinv(to_frame([PTS[i] for i in tup])) @ BF) % p
        if all(norm((A @ v) % p) in Sn for v in PTS): out.append(A)
    return out
GENS = P.get('GENS')
if GENS is None:
    GENS = stabilizer()
    g = next(a for a in range(2, p) if all(pow(a, e, p) != 1 for e in range(1, p - 1))) if p > 2 else 1
    GENS = GENS + [np.eye(kD, dtype=np.int64) * g]
    print(f'stabilizer of the points: {len(GENS) - 1} projectivities, plus the scalar {g}', flush=True)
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
        fo.write(f'{p} {r} {t} {DT}\n{len(reps)} ' + ' '.join(map(str, reps)) + f'\n{len(V)} ' + ' '.join(map(str, V.tolist())) + '\n')
        fo.write(' '.join(map(str, cw.tolist())) + '\n')
    print('exported to', os.environ['EXPORT']); sys.exit(0)

# ---- search --------------------------------------------------------------------------------------------------
MAXW = DT - 3          # z on the earlier syndromes; with z_v, z_t != 0 the condition is void unless wt(z) <= DT - 3

def combos(S):
    """z in F_p^|S| with wt(z) <= MAXW: (syndrome sum z_i s_i, wt(z), sum z mod p)"""
    syn = np.array([0]); wt = np.array([0]); sm = np.array([0])
    for s in S:
        a = np.arange(p)
        syn = toint((Dg[syn][:, None, :] + a[None, :, None] * Dg[s][None, None, :]) % p).ravel()
        wt = (wt[:, None] + (a[None, :] != 0)).ravel(); sm = ((sm[:, None] + a[None, :]) % p).ravel()
        keep = wt <= MAXW; syn, wt, sm = syn[keep], wt[keep], sm[keep]
    return syn, wt, sm

CHUNK = 4_000_000
def filt(S, v, T):
    """keep t in T such that all z with z_v != 0 and z_t != 0 (coefficients on S arbitrary) satisfy the condition"""
    if len(T) == 0: return T
    syn, wt, sm = combos(S)
    b = np.arange(1, p)
    base = toint((Dg[syn][:, None, :] + b[None, :, None] * Dg[v][None, None, :]) % p).ravel()
    bwt = np.repeat(wt + 1, p - 1); bsm = ((sm[:, None] + b[None, :]) % p).ravel()
    good = np.ones(len(T), bool)
    for a in range(1, p):
        thr = DT - (bwt + 1) - (((bsm + a) % p) != 0)
        need = thr > 0
        if not need.any(): continue
        bb = base[need]; th = thr[need]
        step = max(1, CHUNK // max(1, len(T)))
        for i in range(0, len(bb), step):
            idx = np.nonzero(good)[0]
            if len(idx) == 0: return T[good]
            sy = toint((Dg[bb[i:i + step]][:, None, :] + a * Dg[T[idx]][None, :, :]) % p)
            good[idx] &= (cw[sy] >= th[i:i + step][:, None]).all(axis=0)
    return T[good]

def solve_rep(s):
    digs = Dg[s]; A, piv = rref(np.concatenate([H % p, digs[:, None]], axis=1))
    x = np.zeros(m, dtype=np.int64)
    for i, c in enumerate(piv): x[c] = A[i][m]
    assert toint((H @ x) % p) == s
    return x

def verify(S):
    """generator matrix of C, its dimension and minimum distance (every DT-1 columns of a parity check matrix
    independent, and some DT columns dependent)"""
    s = [0] + list(S); rows = []
    for i in range(1, t):
        y = np.zeros(t, dtype=np.int64); y[i] = 1; y[0] = p - 1
        rows.append(np.concatenate([y, solve_rep(s[i])]))
    for g in G: rows.append(np.concatenate([np.zeros(t, dtype=np.int64), g]))
    Gc = np.array(rows) % p; n_ = t + m; k_ = rank(Gc)
    Hc = nullspace(Gc)
    d = next(dd for dd in range(1, n_ + 2) if any(rank(Hc[:, list(c)]) < dd for c in combinations(range(n_), dd)))
    return Gc, k_, d

MAXSOL = int(os.environ.get('MAXSOL', '0'))
sols = 0; nodes = [0] * (t + 1); T0 = 0.0
def rec(S, cand):
    global sols
    nodes[len(S)] += 1
    if len(S) == t - 1:
        sols += 1
        Gc, k_, d = verify(S)
        print('SOLUTION', S, f'code [{t + m},{k_},{d}]_{p}', 'rows', [''.join(map(str, row)) for row in Gc], flush=True)
        if MAXSOL and sols >= MAXSOL: print('stop after MAXSOL solutions', flush=True); sys.exit(0)
        return
    for i, v in enumerate(cand):
        if len(S) == 1 and i % 50 == 0:
            print(f'  s3 {i}/{len(cand)} nodes {nodes} {time.time() - T0:.0f}s', flush=True)
        rest = cand[i + 1:]
        if len(rest) < t - 2 - len(S): break       # not enough candidates left for the remaining positions
        rec(S + [int(v)], filt(S, int(v), rest) if len(S) + 1 < t - 1 else rest)

if os.environ.get('VERIFY'):
    Gc, k_, d = verify([int(x) for x in os.environ['VERIFY'].split()])
    print(f'code [{t + m},{k_},{d}]_{p}', 'rows', [''.join(map(str, row)) for row in Gc]); sys.exit(0)
lo, hi = int(sys.argv[2]), int(sys.argv[3])
for rr in range(lo, min(hi, len(reps))):
    t0 = T0 = time.time(); s2 = reps[rr]
    c = np.sort(filt([], s2, V[V != s2]))
    before = sols
    rec([s2], c)
    print(f'rep {rr}: s2={s2}, {len(c)} candidates for s3, solutions {sols - before}, nodes per depth {nodes}, {time.time() - t0:.0f}s', flush=True)
print('total solutions', sols, flush=True)
