"""Verify LP certificates that use bounds from a table and from the certificates before them.

Usage: python3 src/verify_chain.py TABLE ORDER CERTDIR

TABLE: lines "q n k u", upper bounds that are assumed (all other entries: Singleton bound).
ORDER: lines "N q n k d", the certificates CERTDIR/q{q}_n{n}_k{k}_d{d}.json in the order of the run.
Each certificate is checked in exact arithmetic (verify_lp.verify) against TABLE, lowered by the
certificates before it: if there is no [n0,k0,d0]_q code, then for m >= n0 and j >= k0
    d_q(m, j) <= d0 - 1 + max(0, (m - n0) - (j - k0)),
since shortening an [m,j,d']_q code j - k0 times and puncturing it (or appending zero coordinates)
to length n0 gives an [n0,k0,d'-max(0,(m-n0)-(j-k0))]_q code. For q = 2 and even d0, there is also
no [n0-1,k0,d0-1]_2 code, since adding a parity check coordinate would give an [n0,k0,d0]_2 code.
No certificate depends on itself or on a later one.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
from verify_lp import verify

def main():
    table, order, certdir = sys.argv[1:4]
    U = {}
    for line in open(table):
        a = list(map(int, line.split()))
        U[(a[0], a[1], a[2])] = a[3]
    done = {}
    bad = 0; checked = 0
    for line in open(order):
        f = line.split()
        if not f: continue
        q, n, k, d = map(int, f[1:5])
        prev = done.setdefault(q, [])
        def u(m, j, q=q, prev=prev):
            if j <= 0: return 10 ** 9
            if m < j: return -1
            b = min(U.get((q, m, j), m - j + 1), m - j + 1)
            for n0, k0, d0 in prev:
                if m >= n0 and j >= k0:
                    b = min(b, d0 - 1 + max(0, (m - n0) - (j - k0)))
            return b
        c = json.load(open(os.path.join(certdir, f'q{q}_n{n}_k{k}_d{d}.json')))
        assert (c['q'], c['n'], c['k'], c['d']) == (q, n, k, d)
        try: ok = verify(c, u)
        except AssertionError: ok = False
        checked += 1
        if not ok:
            bad += 1; print('INVALID', q, n, k, d)
        else:
            prev.append((n, k, d))
            if q == 2 and d % 2 == 0 and k <= n - 1:
                prev.append((n - 1, k, d - 1))
    print(f'{checked} certificates checked, {bad} invalid')
    sys.exit(1 if bad else 0)

if __name__ == '__main__':
    main()
