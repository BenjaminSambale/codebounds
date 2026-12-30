"""6-arcs in PG(3,7) (6 points, any 4 linearly independent): fix the frame e1..e4, e1+..+e4 (PGL(4,7) is sharply
transitive on frames) and find all sixth points z; orbits of the frame stabilizer (S_5) on them; check that the
6 points (1,t,t^2,t^3), t = 1..6, form such a set."""
import itertools
P = 7
def norm(v):
    f = next(x for x in v if x % P); i = pow(f, P - 2, P); return tuple(x * i % P for x in v)
def rank(M):
    M = [list(r) for r in M]; r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] % P), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; iv = pow(M[r][c], P - 2, P); M[r] = [x * iv % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % P: f = M[i][c]; M[i] = [(a - f * b) % P for a, b in zip(M[i], M[r])]
        r += 1
    return r
def general(S): return all(rank(c) == 4 for c in itertools.combinations(S, 4))
F = [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,1,1)]
pts = sorted({norm(v) for v in itertools.product(range(P), repeat=4) if any(v)})
Z = [z for z in pts if z not in F and general(F + [z])]
def solve(M, b):  # solve M x = b mod P (M 4x4 invertible)
    A = [list(M[i]) + [b[i]] for i in range(4)]
    for c in range(4):
        p = next(i for i in range(c, 4) if A[i][c] % P); A[c], A[p] = A[p], A[c]
        iv = pow(A[c][c], P - 2, P); A[c] = [x * iv % P for x in A[c]]
        for i in range(4):
            if i != c and A[i][c]: f = A[i][c]; A[i] = [(a - f * bb) % P for a, bb in zip(A[i], A[c])]
    return [A[i][4] for i in range(4)]
def proj(src, dst):
    """matrix mapping the frame src (5 points) to dst (5 points)"""
    def base(fr):
        B = [list(c) for c in zip(*fr[:4])]  # columns
        lam = solve(B, fr[4])
        return [[B[i][j] * lam[j] % P for j in range(4)] for i in range(4)]
    Bs, Bd = base(src), base(dst)
    # Bs^-1
    inv = [solve(Bs, [1 if i == j else 0 for i in range(4)]) for j in range(4)]
    Binv = [[inv[j][i] for j in range(4)] for i in range(4)]
    return [[sum(Bd[i][k] * Binv[k][j] for k in range(4)) % P for j in range(4)] for i in range(4)]
G = [proj(F, list(p)) for p in itertools.permutations(F)]
seen = set(); orbits = []
for z in Z:
    if z in seen: continue
    o = {norm([sum(g[i][j] * z[j] for j in range(4)) for i in range(4)]) for g in G}
    seen |= o; orbits.append(len(o))
print('sixth points', len(Z), 'orbits under S5', orbits)
A = [(1, t, t * t % P, t ** 3 % P) for t in range(1, 7)]
print('cubic points t=1..6 general:', general(A))
