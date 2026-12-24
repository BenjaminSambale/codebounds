# every 8-arc of PG(2,7) lies on a conic: WLOG it contains the frame e1,e2,e3,(1,1,1)
from itertools import combinations, product
p = 7
pts = []
for v in product(range(p), repeat=3):
    if any(v):
        f = next(x for x in v if x); inv = pow(f, p - 2, p)
        w = tuple(x * inv % p for x in v)
        if w not in pts: pts.append(w)
assert len(pts) == 57
def det(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
def rank(M):
    M = [list(r) for r in M]; rk = 0
    for c in range(len(M[0])):
        q = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if q is None: continue
        M[rk], M[q] = M[q], M[rk]; iv = pow(M[rk][c], p - 2, p)
        M[rk] = [x * iv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
frame = [(1,0,0), (0,1,0), (0,0,1), (1,1,1)]
rest = [q for q in pts if q not in frame and all(det(a, b, q) for a, b in combinations(frame, 2))]
narcs = 0; nconic = 0
def ext(arc, cand, need):
    global narcs, nconic
    if need == 0:
        narcs += 1
        M = [[x*x % p, y*y % p, z*z % p, x*y % p, x*z % p, y*z % p] for x, y, z in arc]
        if rank(M) <= 5: nconic += 1
        return
    for i, q in enumerate(cand):
        new = [r for r in cand[i+1:] if all(det(a, q, r) for a in arc)]
        ext(arc + [q], new, need - 1)
ext(frame, rest, 4)
print('8-arcs through the frame:', narcs, 'on a conic:', nconic)
