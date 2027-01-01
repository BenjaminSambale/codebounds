"""Arguments (after 'q K R N') for prescg8 for the structured cyclic cases.
 u32_23: g = I + N (Jordan 3+2), forced e3 and e3 + e0, symmetry: the stabilizer of {e3, e3+e0} in C(g)
 u32_20: the same for N = 20 (test)
 u32_22: same with forced e3 only (test, a solution exists)
 d2_23:  g = diag(1,1,1,-1,-1), forced e0, e1, e2, symmetry: monomial on <e0,e1,e2> times GL(2,9) on <e3,e4>
Coordinates are numbered from 0 here: e0, ..., e4 are the vectors e_1, ..., e_5 of the note.
Field encoding a + 3b = a + b*i; 2 = -1.  Usage: mkargs.py NAME [MAXSOL]"""
import sys, random
random.seed(1)
K = 5


def alg(a0, a1, a2, b0, b1, x1, x2, y1, y2):  # centralizer algebra of N, layout as in c3sq.c
    A = [[0] * K for _ in range(K)]
    A[0][0] = A[1][1] = A[2][2] = a0; A[0][1] = A[1][2] = a1; A[0][2] = a2
    A[3][3] = A[4][4] = b0; A[3][4] = b1
    A[0][3] = A[1][4] = x1; A[0][4] = x2
    A[3][1] = A[4][2] = y1; A[3][2] = y2
    return A


def flat(M):
    return [x for r in M for x in r]


def r9():
    return random.randrange(9)


name = sys.argv[1]
if name.startswith('u32'):
    g = alg(1, 1, 0, 1, 1, 0, 0, 0, 0)
    syms = []
    if name in ('u32_23', 'u32_20'):
        forced = [[0, 0, 0, 1, 0], [1, 0, 0, 1, 0]]
        for _ in range(12):
            syms.append(alg(1, r9(), r9(), 1, r9(), 0, r9(), r9(), r9()))
        syms.append(alg(2, 0, 0, 1, 0, 1, 0, 0, 0))  # t -> 1 - t on e3 + t e0
    else:
        forced = [[0, 0, 0, 1, 0]]
        for _ in range(12):
            syms.append(alg(random.randrange(1, 9), r9(), r9(), 1, r9(), 0, r9(), r9(), r9()))
elif name == 'd2_23':
    g = [[1 if i == j and i < 3 else 2 if i == j else 0 for j in range(K)] for i in range(K)]
    forced = [[1 if i == j else 0 for i in range(K)] for j in range(3)]
    syms = []
    P01 = [[0, 1, 0, 0, 0], [1, 0, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]]
    P012 = [[0, 0, 1, 0, 0], [1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]]
    syms += [P01, P012]
    for _ in range(4):
        d = [random.randrange(1, 9) for _ in range(3)]
        syms.append([[d[i] if i == j and i < 3 else (1 if i == j else 0) for j in range(K)] for i in range(K)])
    # random invertible 2x2 blocks on <e3,e4> (determinant checked in F_9 via the tables of prescg: use small list)
    blocks = [[[0, 1], [1, 0]], [[1, 1], [0, 1]], [[3, 0], [0, 1]], [[1, 0], [1, 1]], [[4, 1], [1, 0]], [[1, 3], [0, 1]]]
    for B in blocks:
        M = [[1 if i == j else 0 for j in range(K)] for i in range(K)]
        M[3][3], M[3][4], M[4][3], M[4][4] = B[0][0], B[0][1], B[1][0], B[1][1]
        syms.append(M)
else:
    sys.exit('unknown')
maxsol = sys.argv[2] if len(sys.argv) > 2 else '1'
out = ['1'] + list(map(str, flat(g))) + [maxsol, str(len(forced))] + [str(x) for f in forced for x in f] + [str(len(syms))]
out += [str(x) for M in syms for x in flat(M)]
print(' '.join(out))
