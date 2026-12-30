"""Reads lines SOLUTION p1 p2 ... (points of PG(4,7) as digit strings) and checks that any four points are linearly
independent over F_7, by Gaussian elimination."""
import sys, itertools
P=7
def rank(M):
    M=[r[:] for r in M]; r=0
    for c in range(len(M[0])):
        p=next((i for i in range(r,len(M)) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=pow(M[r][c],P-2,P); M[r]=[x*iv%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[(a-f*b)%P for a,b in zip(M[i],M[r])]
        r+=1
    return r
for line in sys.stdin:
    if not line.startswith('SOLUTION'): continue
    S=[[int(ch) for ch in w] for w in line.split()[1:]]
    ok=all(rank(list(c))==4 for c in itertools.combinations(S,4))
    print(len(S),'valid' if ok else 'INVALID')
