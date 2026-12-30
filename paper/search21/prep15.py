"""Data for j15.c: the 6 points A = (1,t,t^2,t^3,0), t = 1..6, of the hyperplane H: x5 = 0, and generators of the group
G of collineations of PG(4,7) fixing H and A: the stabilizer of A in GL(4,7) (all projectivities of PG(3,7) mapping
A to A, lifted), the translations x -> x + x5 e_i and the homothety diag(3,3,3,3,1).  Output: prep15.txt"""
import itertools
exec(open('arc6.py').read().split("F = [")[0])  # norm, rank, general
P = 7
def solve(M, b):
    A = [list(M[i]) + [b[i]] for i in range(4)]
    for c in range(4):
        p = next(i for i in range(c, 4) if A[i][c] % P); A[c], A[p] = A[p], A[c]
        iv = pow(A[c][c], P - 2, P); A[c] = [x * iv % P for x in A[c]]
        for i in range(4):
            if i != c and A[i][c]: f = A[i][c]; A[i] = [(a - f * bb) % P for a, bb in zip(A[i], A[c])]
    return [A[i][4] for i in range(4)]
def base(fr):
    B = [list(c) for c in zip(*fr[:4])]
    lam = solve(B, fr[4])
    return [[B[i][j] * lam[j] % P for j in range(4)] for i in range(4)]
def proj(src, dst):
    Bs, Bd = base(src), base(dst)
    inv = [solve(Bs, [1 if i == j else 0 for i in range(4)]) for j in range(4)]
    Binv = [[inv[j][i] for j in range(4)] for i in range(4)]
    return [[sum(Bd[i][k] * Binv[k][j] for k in range(4)) % P for j in range(4)] for i in range(4)]
A = [(1, t, t * t % P, t ** 3 % P) for t in range(1, 7)]
assert general(A)
stab = []
for img in itertools.permutations(A, 5):
    M = proj(A[:5], list(img))
    z = norm([sum(M[i][j] * A[5][j] for j in range(4)) for i in range(4)])
    if z in A and z not in img: stab.append(M)
print('stabilizer of A in PGL(4,7):', len(stab))
gens = []
for M in stab: gens.append([M[i][:] + [0] for i in range(4)] + [[0, 0, 0, 0, 1]])
for i in range(4):
    T = [[1 if r == c else 0 for c in range(5)] for r in range(5)]; T[i][4] = 1; gens.append(T)
gens.append([[3 if r == c and r < 4 else (1 if r == c else 0) for c in range(5)] for r in range(5)])
with open('prep15.txt', 'w') as f:
    f.write('%d\n' % len(A))
    for a in A: f.write(' '.join(map(str, list(a) + [0])) + '\n')
    f.write('%d\n' % len(gens))
    for g in gens: f.write(' '.join(str(x) for r in g for x in r) + '\n')
