"""Exhaustive search for [15,8,7]_7 codes (dual distance 7).

Every such code C has (after a monomial transformation) a dual word u = (1,...,1,0,...,0) of weight 7 with support
T = {1..7}; the words of C vanishing on T form the [8,2,7]_7 code C2 (doubly extended Reed-Solomon code) on the
other 8 coordinates, and C restricted to T is the zero-sum code U = u^perp. Hence C is determined by syndromes
s_1, ..., s_7 in F_7^8 / C2 = F_7^6 (syndromes w.r.t. a parity check matrix H2 of C2), with s_1 = 0 after a
translation: C = {(y, x) : sum y_i = 0, H2 x = sum y_i s_i}. C has minimum distance 7 iff for all nonzero y in U:
    wt(y) + cw(sum y_i s_i) >= 7,      cw = coset weight (minimum weight in the coset of C2).
With y = (-sum z, z), z in F_7^6 the coefficients of s_2..s_7: wt(y) = wt(z) + [sum z != 0].

Search: s_2 runs over orbit representatives of GL(2,7) (acting on C2 by monomial maps, hence on the syndromes) on the
syndromes of coset weight 5 (the pair conditions force cw(s_i) = 5); s_3 < s_4 < ... < s_7 (as integers, the
indices 3..7 can be permuted). Candidates are filtered with all conditions involving the chosen syndromes.
Usage: python3 search15.py REP_INDEX_FROM REP_INDEX_TO   (prints solutions and statistics)
"""
import sys, time
import numpy as np
import os
p = 7; N = p ** 6; pw = p ** np.arange(6)
DT = int(os.environ.get('DT', '7')); MAXSOL = int(os.environ.get('MAXSOL', '0'))
cw = np.load('cw15.npy'); H2 = np.load('H2.npy')
D = (np.arange(N)[:, None] // pw) % p                       # digits of all syndromes
def toint(digs): return (digs * pw).sum(-1)

# ---- action of GL(2,7) on syndromes ---------------------------------------------------------------------------
pts = [np.array([1, t]) for t in range(7)] + [np.array([0, 1])]   # C2 = {(x . v_i)_i}: v_i = (1,t) and (0,1)
G2 = np.array([[v[0] for v in pts], [v[1] for v in pts]])
assert not ((G2 @ H2.T) % p).any()
inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]
def monomial(A):
    """permutation pi and scalars for A in GL(2,7): A v_i = lam_i v_{pi(i)}; codeword map c'_{pi(i)} = c_i / lam_i"""
    pi, lam = [], []
    for v in pts:
        w = (A @ v) % p
        for j, u in enumerate(pts):
            for l in range(1, p):
                if ((l * u) % p == w).all(): pi.append(j); lam.append(l)
    return pi, lam
# coset representatives: x supported on 6 coordinates where H2 is invertible
def solve_basis():
    from itertools import combinations
    for S in combinations(range(8), 6):
        M = H2[:, S] % p
        # invert M mod p by Gauss-Jordan
        A = np.concatenate([M, np.eye(6, dtype=np.int64)], axis=1) % p
        ok = True
        for c in range(6):
            r = next((i for i in range(c, 6) if A[i, c]), None)
            if r is None: ok = False; break
            A[[c, r]] = A[[r, c]]; A[c] = (A[c] * inv[A[c, c]]) % p
            for i in range(6):
                if i != c and A[i, c]: A[i] = (A[i] - A[i, c] * A[c]) % p
        if ok: return S, A[:, 6:]
S6, Minv = solve_basis()
X = np.zeros((N, 8), dtype=np.int64); X[:, list(S6)] = (D @ Minv.T) % p       # H2 X^T = s
assert (toint((X @ H2.T) % p) == np.arange(N)).all()
def synperm(A):
    pi, lam = monomial(A)
    Y = np.zeros_like(X)
    for i in range(8): Y[:, pi[i]] = (X[:, i] * inv[lam[i]]) % p
    return toint((Y @ H2.T) % p)
gens = [synperm(np.array([[3, 0], [0, 1]])), synperm(np.array([[p - 1, 1], [p - 1, 0]]))]
V5 = np.nonzero(cw >= DT - 2)[0]
orb = -np.ones(N, dtype=np.int64); reps = []
for v in V5:
    if orb[v] >= 0: continue
    orb[v] = len(reps); reps.append(int(v)); stack = [int(v)]
    while stack:
        x = stack.pop()
        for g in gens:
            y = int(g[x])
            if orb[y] < 0: orb[y] = orb[v]; stack.append(y)
sizes = np.bincount(orb[V5])
print('GL(2,7)-orbits on coset weight 5 syndromes:', len(reps), 'sizes', sizes.tolist(), flush=True)

# ---- search ----------------------------------------------------------------------------------------------------
def combos(S):
    """all z in F_7^|S|: (syndrome sum z_i s_i, wt(z), sum z mod 7)"""
    syn = np.array([0]); wt = np.array([0]); sm = np.array([0])
    for s in S:
        a = np.arange(p)
        syn = toint((D[syn][:, None, :] + a[None, :, None] * D[s][None, None, :]) % p).ravel()
        wt = (wt[:, None] + (a[None, :] != 0)).ravel(); sm = ((sm[:, None] + a[None, :]) % p).ravel()
    return syn, wt, sm

def filt(S, v, T):
    """keep t in T such that all z with z_v != 0 and z_t != 0 (coefficients on S arbitrary) satisfy the condition"""
    syn, wt, sm = combos(S)
    keep = wt <= DT - 3                                # threshold DT - (wt+2) - [..] >= 1 only if wt <= DT - 3
    syn, wt, sm = syn[keep], wt[keep], sm[keep]
    b = np.arange(1, p)
    base = toint((D[syn][:, None, :] + b[None, :, None] * D[v][None, None, :]) % p).ravel()
    bwt = np.repeat(wt + 1, 6); bsm = ((sm[:, None] + b[None, :]) % p).ravel()
    good = np.ones(len(T), bool)
    for a in range(1, p):
        thr = DT - (bwt + 1) - (((bsm + a) % p) != 0)              # per base combo
        need = thr > 0
        if not need.any(): continue
        sy = toint((D[base[need]][:, None, :] + a * D[T][None, :, :]) % p)     # K x M
        good &= (cw[sy] >= thr[need][:, None]).all(axis=0)
    return T[good]

def first_filter(s2):
    """candidates t (cw 5) compatible with s_2 alone"""
    T = V5[V5 != s2]
    return filt([], s2, T)

sols = 0; nodes = [0] * 8; T0 = 0.0
def rec(S, cand):
    global sols, T0
    nodes[len(S)] += 1
    if len(S) == 6:
        sols += 1; print('SOLUTION', S, flush=True)
        if MAXSOL and sols >= MAXSOL: sys.exit(0)
        return
    for i, v in enumerate(cand):
        if len(S) == 1 and i % 50 == 0:
            print(f'  s3 {i}/{len(cand)} nodes {nodes} {time.time() - T0:.0f}s', flush=True)
        rest = cand[i + 1:]
        if len(rest) < 5 - len(S): break             # not enough candidates left for the remaining positions
        rec(S + [int(v)], filt(S, int(v), rest) if len(S) + 1 < 6 else rest)

lo, hi = int(sys.argv[1]), int(sys.argv[2])
for r in range(lo, min(hi, len(reps))):
    t0 = T0 = time.time(); s2 = reps[r]
    c = np.sort(first_filter(s2))
    before = sols
    rec([s2], c)
    print(f'rep {r}: s2={s2}, {len(c)} candidates for s3, solutions {sols - before}, nodes per depth {nodes}, {time.time() - t0:.0f}s', flush=True)
print('total solutions', sols)
