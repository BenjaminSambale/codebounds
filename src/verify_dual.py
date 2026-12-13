"""Independent exact check of nonexistence certificates of the LP with dual distance cases.

Usage: python3 src/verify_dual.py TABLE CERT.json [CERT.json ...]        (TABLE: lines "q n k [lb] ub")

The certificates are checked in the given order. A valid certificate for [n0,k0,d0]_q lowers the table for
the certificates after it: for m >= n0 and r >= k0,
    d_q(m,r) <= d0 - 1 + max(0, (m - n0) - (r - k0)),
since shortening an [m,r,d']_q code r - k0 times and puncturing it (or appending zero coordinates) to length
n0 gives an [n0,k0,d'-max(0,(m-n0)-(r-k0))]_q code. For q = 2 and even d0 there is also no [n0-1,k0,d0-1]_2
code.

Claim of a certificate: there is no [n,k,d]_q code C with minimum distance exactly d.
Let j be the minimum distance of D = C^perp. Then j <= k+1, j <= u(n,n-k) and u(n-j,k-j+1) >= d
(construction Y1), where u is the table of upper bounds. For each such j the certificate contains multipliers.
With A_w, B_i the weight distributions of C and D, Q = q^k and K_i the Krawtchouk polynomials of length n:
  A_w = 0 for w in ZA:  1 <= w < d;  w odd (q = 2, d even, C may be assumed to be even);
                        (q-1)w < qd and u(n-w,k-1) < d-w+ceil(w/q)            (residual code of C);
                        n-k-w+1 >= 1 and u(n-w,n-k-w+1) < j                   (D shortened on the support);
  B_i = 0 for i in ZB:  i < j;  i <= k and u(n-i,k-i+1) < d                   (C shortened on the support);
                        (q-1)i < qj, n-k-1 >= 1 and u(n-i,n-k-1) < j-i+ceil(i/q)   (residual code of D);
  sum_w A_w = Q-1,  A_d >= q-1,  0 <= A_w <= cwb(q,n,d,w),
  Q B_i = K_i(0) + sum_w K_i(w) A_w >= 0,  B_j >= q-1,  B_i <= cwb(q,n,j,i).
Multipliers: t (sum), m >= 0 (A_d), y_i (free for i in ZB, else >= 0), c_i <= 0 (upper bound on B_i),
s_w <= 0 (upper bound on A_w). The certificate is valid if for every admissible w
    t + [w = d] m + sum_i (y_i + c_i) K_i(w) + s_w <= 0
and t (Q-1) + m (q-1) + sum_i y_i r_i + sum_i c_i (cwb(q,n,j,i) Q - K_i(0)) + sum_w s_w cwb(q,n,d,w) > 0,
where r_i = -K_i(0) + [i = j] (q-1) Q. Then the system has no solution.
"""
import sys, os, json
from math import comb
from fractions import Fraction
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lpbound import cwb

def kr(q, n, i, w):
    return sum((-1) ** s * (q - 1) ** (i - s) * comb(w, s) * comb(n - w, i - s) for s in range(i + 1))

def load(fn):
    U = {}
    for line in open(fn):
        a = line.split()
        if len(a) >= 4 and a[0].isdigit():
            key, v = (int(a[0]), int(a[1]), int(a[2])), int(a[-1])
            U[key] = min(U.get(key, v), v)
    return U

def check(cert, U, prev=()):
    q, n, k, d = cert['q'], cert['n'], cert['k'], cert['d']
    def u(m, r):
        if r <= 0: return 10 ** 9
        if m < r: return -1
        b = min(U.get((q, m, r), m - r + 1), m - r + 1)
        for q0, n0, k0, d0 in prev:
            if q0 == q and m >= n0 and r >= k0: b = min(b, d0 - 1 + max(0, (m - n0) - (r - k0)))
        return b
    Q = q ** k
    if u(n, k) > d: return False                           # a code with larger minimum distance is not excluded
    need = [j for j in range(1, min(k + 1, u(n, n - k)) + 1) if u(n - j, k - j + 1) >= d]
    for j in need:
        c = cert['cases'].get(str(j))
        if c is None: return False
        ZA = set(range(1, d))
        if q == 2 and d % 2 == 0: ZA |= set(range(1, n + 1, 2))
        for w in range(d, n + 1):
            if (q - 1) * w < q * d and u(n - w, k - 1) < d - w + (-(-w // q)): ZA.add(w)
            if n - k - w + 1 >= 1 and u(n - w, n - k - w + 1) < j: ZA.add(w)
        ZB = set(range(1, j))
        for i in range(j, n + 1):
            if i <= k and u(n - i, k - i + 1) < d: ZB.add(i)
            if (q - 1) * i < q * j and n - k - 1 >= 1 and u(n - i, n - k - 1) < j - i + (-(-i // q)): ZB.add(i)
        if j in ZB or d in ZA: continue                   # no word of weight j in D or of weight d in C
        t = Fraction(c.get('t', 0)); m = Fraction(c.get('m', 0))
        y = {int(i): Fraction(v) for i, v in c.get('y', {}).items()}
        cc = {int(i): Fraction(v) for i, v in c.get('c', {}).items()}
        s = {int(w): Fraction(v) for w, v in c.get('s', {}).items()}
        if m < 0 or any(v > 0 for v in cc.values()) or any(v > 0 for v in s.values()): return False
        if any(v < 0 and i not in ZB for i, v in y.items()): return False
        if any(i < j or i in ZB for i in cc): return False
        if any(not 1 <= i <= n for i in list(y) + list(cc)): return False
        W = [w for w in range(d, n + 1) if w not in ZA]
        if any(w not in W for w in s): return False
        idx = sorted(set(y) | set(cc))
        for w in W:
            lhs = t + (m if w == d else 0) + s.get(w, 0)
            lhs += sum((y.get(i, 0) + cc.get(i, 0)) * kr(q, n, i, w) for i in idx)
            if lhs > 0: return False
        val = t * (Q - 1) + m * (q - 1) + sum(v * cwb(q, n, d, w) for w, v in s.items())
        for i, v in y.items(): val += v * (-kr(q, n, i, 0) + ((q - 1) * Q if i == j else 0))
        for i, v in cc.items(): val += v * (cwb(q, n, j, i) * Q - kr(q, n, i, 0))
        if val <= 0: return False
    return True

if __name__ == '__main__':
    U = load(sys.argv[1]); bad = 0; prev = []
    for fn in sys.argv[2:]:
        cert = json.load(open(fn))
        ok = check(cert, U, prev); bad += not ok
        if ok:
            q, n, k, d = cert['q'], cert['n'], cert['k'], cert['d']
            prev.append((q, n, k, d))
            if q == 2 and d % 2 == 0 and k <= n - 1: prev.append((q, n - 1, k, d - 1))
        print(f'no [{cert["n"]},{cert["k"]},{cert["d"]}]_{cert["q"]} code:', 'valid' if ok else 'INVALID')
    sys.exit(1 if bad else 0)
