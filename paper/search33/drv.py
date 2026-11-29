"""Driver for the search for a ternary [33,18,10] code.

Usage: python3 drv.py PAGE_33_18.html PAGE_23_7.html mode [args]
  check            : validate t3 on the Pless code [36,18,12] (minimum distance, weight distribution) and on
                     the [23,7,12] code (coset leader weights, known from no_24_8_12_ternary.py)
  ext S P1 P2      : the [33,17,10] code obtained from the Pless code by shortening at S and puncturing at
                     P1, P2 (0-based); print its coset leader weights. A coset of weight >= 10 would give a
                     [33,18,10] code.
  extrandom N SEED : the same for N random choices of (S, P1, P2)
"""
import sys, re, random, subprocess

def parse(page):
    rows = []
    for line in open(page):
        line = re.sub(r'<[^>]*>', '', line)
        m = re.match(r'\s*\[\s*([0-2](?:\s*,\s*[0-2])+)\s*\]', line)
        if m: rows.append([int(x) for x in m.group(1).split(',')])
    return rows

def blocks(rows):
    """split consecutive rows of equal length into matrices"""
    out, cur = [], []
    for r in rows:
        if cur and len(r) != len(cur[0]):
            out.append(cur); cur = []
        cur.append(r)
    if cur: out.append(cur)
    return out

def t3(mode, mats, arg=None):
    inp = ''.join(f'{len(M[0])} {len(M)}\n' + '\n'.join(''.join(map(str, r)) for r in M) + '\n' for M in mats)
    cmd = ['./t3', mode] + ([str(arg)] if arg is not None else [])
    return subprocess.run(cmd, input=inp, capture_output=True, text=True, check=True).stdout

def rank_rows(M):
    """row reduce mod 3, return a basis"""
    M = [r[:] for r in M]; basis = []; n = len(M[0]); r = 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        inv = 1 if M[r][c] == 1 else 2
        M[r] = [(x * inv) % 3 for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % 3 for a, b in zip(M[i], M[r])]
        r += 1
    return M[:r]

def shorten_puncture(G, S, P):
    """words of span(G) that vanish at S, with coordinates S and P removed"""
    n = len(G[0])
    G = rank_rows(G)
    # bring a row with nonzero at S to eliminate S from the others
    p = next((i for i in range(len(G)) if G[i][S]), None)
    if p is not None:
        piv = G[p]; inv = 1 if piv[S] == 1 else 2
        piv = [(x * inv) % 3 for x in piv]
        G = [[(a - r[S] * b) % 3 for a, b in zip(r, piv)] for i, r in enumerate(G) if i != p]
    keep = [j for j in range(n) if j != S and j not in P]
    return rank_rows([[r[j] for j in keep] for r in G])

if __name__ == '__main__':
    page3318, page237, mode = sys.argv[1:4]
    P36 = [M for M in blocks(parse(page3318)) if len(M[0]) == 36][0]
    G237 = [M for M in blocks(parse(page237)) if len(M[0]) == 23][0]
    assert len(P36) == 18 and len(G237) == 7
    if mode == 'check':
        print('[36,18] Pless:', t3('dist', [P36]).strip())
        print('[23,7]:', t3('coset', [G237]).strip())
    elif mode == 'ext':
        S, P1, P2 = map(int, sys.argv[4:7])
        C = shorten_puncture(P36, S, (P1, P2))
        print(len(C[0]), len(C), t3('mind', [C], 10).strip(), t3('coset', [C]).strip().replace('\n', ' | '), flush=True)
    elif mode == 'extrandom':
        N, seed = int(sys.argv[4]), int(sys.argv[5])
        rnd = random.Random(seed)
        for _ in range(N):
            S, P1, P2 = rnd.sample(range(36), 3)
            C = shorten_puncture(P36, S, (P1, P2))
            print(S, P1, P2, len(C), t3('coset', [C]).strip().replace('\n', ' | '), flush=True)
