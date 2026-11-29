"""Delsarte linear programming bound with table lookups: exact parts.

Let C be an [n,k,d]_q code and A_w, B_j the weight distributions of C and its dual. Then
  * A_w = 0 for 1 <= w < d, and for odd w if q = 2 and d is even (we may assume C even);
  * A_w = 0 if (q-1)w < qd and the residual code [n-w, k-1, >= d-w+ceil(w/q)]_q does not exist;
  * B_j = 0 for 1 <= j <= k if an [n-j, k-j+1, >= d]_q code does not exist (construction Y1)
(exclusions). If the MacWilliams inequalities with these restrictions are infeasible, a Farkas
certificate proves that C does not exist (farkas_value). The stronger variant (cw_value) adds the
bounds A_w <= cwbound(q,n,d,w) and the inequalities of extra_rows. The certificates are found by
lpmp.py and checked by verify_lp.py; this module contains everything needed for the check.
"""
import sys as _sys
if hasattr(_sys, 'set_int_max_str_digits'): _sys.set_int_max_str_digits(0)
import sys, os, json, math
from fractions import Fraction
from functools import lru_cache

def load(fn):
    """Bounds table with lines "q n k ub" or "q n k lb ub"."""
    L, U, q = {}, {}, None
    for line in open(fn):
        a = list(map(int, line.split()))
        q = a[0]; L[(a[1], a[2])] = a[3] if len(a) > 4 else 1; U[(a[1], a[2])] = a[-1]
    return q, L, U

@lru_cache(maxsize=None)
def kraw(q, n):
    K = [[0] * (n + 1) for _ in range(n + 1)]
    for w in range(n + 1):
        K[0][w] = 1
        if n >= 1: K[1][w] = (q - 1) * n - q * w
        for j in range(1, n):
            num = ((n - j) * (q - 1) + j - q * w) * K[j][w] - (q - 1) * (n - j + 1) * K[j - 1][w]
            K[j + 1][w] = num // (j + 1)
    return K

def ubfun(U):
    def u(n, k):
        if k <= 0: return 10 ** 9
        if n < k: return -1
        return U.get((n, k), n - k + 1)
    return u

def exclusions(q, n, k, d, u):
    """weights of C and of C^perp that must vanish, with justification"""
    ZA = {}
    for w in range(1, d): ZA[w] = ['range']
    if q == 2 and d % 2 == 0:
        for w in range(1, n + 1, 2): ZA.setdefault(w, ['even'])
    for w in range(d, n + 1):
        if w in ZA: continue
        if (q - 1) * w < q * d:
            dd = d - w + (-(-w // q))
            if dd >= 1 and u(n - w, k - 1) < dd: ZA[w] = ['residual', n - w, k - 1, dd]
    ZB = {}
    for j in range(1, min(k, n) + 1):
        if u(n - j, k - j + 1) < d: ZB[j] = ['Y1', n - j, k - j + 1, d]
    return ZA, ZB

def farkas_value(q, n, m, X, Zother, y):
    """exact value z - sum(y)/(q^m-1) with z = min_w -sum_j y_j K_j(w)/K_j(0); > 0 proves infeasibility"""
    K = kraw(q, n)
    for j, v in y.items():
        if v < 0 and j not in Zother: return None
    z = min(-sum(v * Fraction(K[j][w], K[j][0]) for j, v in y.items()) for w in X)
    return z - Fraction(1, q ** m - 1) * sum(y.values())

@lru_cache(maxsize=None)
def cwbound(q, n, d, w):
    """Upper bound on the number of words of weight w in a q-ary code of length n and minimum distance d
    (Johnson bound for constant weight codes): at most 1 if 2w < d, else
    A_q(n,d,w) <= floor(n(q-1)/w * A_q(n-1,d,w-1)); for q = 2 also the complement, and d may be
    replaced by the next even number since two words of the same weight have even distance."""
    if w < 0 or w > n: return 0
    if q == 2: d += d % 2
    if 2 * w < d: return 1
    b = (n * (q - 1) * cwbound(q, n - 1, d, w - 1)) // w
    if q == 2 and 2 * (n - w) >= d:
        b = min(b, (n * cwbound(q, n - 1, d, w)) // (n - w))
    elif q == 2:
        b = min(b, 1)
    return b

@lru_cache(maxsize=None)
def cwbound_strong(n, d, w):
    """Binary version of cwbound with two more estimates for A(n,2delta,w), where 2delta = d rounded up to
    an even number and lambda = w - delta bounds the size of the intersection of two supports
    (S. M. Johnson, On upper bounds for unrestricted binary error-correcting codes, IEEE Trans. Inform.
    Theory 17 (1971), 466-478, (14)-(17)):
      (14)  A <= floor(n (w - lambda) / (w^2 - n lambda))  if w^2 > n lambda, also for n - w instead of w;
      (17)  R words satisfy R(R-1) lambda >= (n-u) m^2 + u (m+1)^2 - wR, where wR = nm + u, 0 <= u < n,
            since the column sums c_i satisfy sum c_i = wR and sum c_i(c_i - 1) <= R(R-1) lambda.
    The recursion of cwbound is applied to these values; the result is never larger than cwbound."""
    if w < 0 or w > n: return 0
    d += d % 2
    if 2 * w < d or 2 * (n - w) < d: return 1
    delta = d // 2
    b = cwbound(2, n, d, w)
    b = min(b, (n * cwbound_strong(n - 1, d, w - 1)) // w, (n * cwbound_strong(n - 1, d, w)) // (n - w))
    for v in (w, n - w):
        lam = v - delta
        if v * v > n * lam:
            b = min(b, (n * (v - lam)) // (v * v - n * lam))
    lam = w - delta
    if b <= 20000:
        for R in range(2, b + 1):
            m, u = divmod(w * R, n)
            if R * (R - 1) * lam < (n - u) * m * m + u * (m + 1) ** 2 - w * R:
                b = R - 1
                break
    return b

def cwb(q, n, d, w):
    """The best available upper bound on the number of words of weight w (cwbound_strong for q = 2)."""
    return cwbound_strong(n, d, w) if q == 2 else cwbound(q, n, d, w)

def cw_value(q, n, k, d, X, ZB, y, z, rows=(), lam=None):
    """Certificate for the variant with A_w <= c_w = cwb(q,n,d,w). With x_w = A_w/q^k, N = q^-k,
    s = 1 - N and Kt_j(w) = K_j(w)/K_j(0), a code gives 0 <= x_w <= c_w/q^k, sum_w x_w = s,
    N + sum_w Kt_j(w) x_w >= 0 with equality for j in ZB, and sum_w r_{i,w} x_w <= rho_i for the
    additional rows i (extra_rows). Hence for y_j >= 0 (j not in ZB), lam_i >= 0 and any z
        0 <= sum_w x_w g_w + N sum_j y_j - s z + sum_i lam_i rho_i
          <= sum_w (c_w/q^k) max(0, g_w) + N sum_j y_j - s z + sum_i lam_i rho_i,
    where g_w = sum_j y_j Kt_j(w) + z - sum_i lam_i r_{i,w}. Returns the right-hand side; a negative
    value proves that there is no [n,k,d]_q code."""
    K = kraw(q, n)
    lam = lam or {}
    if any(v < 0 and j not in ZB for j, v in y.items()): return None
    if any(v < 0 for v in lam.values()): return None
    N = Fraction(1, q ** k); s = 1 - N
    total = N * sum(y.values()) - s * z + sum(lam.get(i, 0) * rho for i, (_, _, rho) in enumerate(rows))
    for w in X:
        g = sum(v * Fraction(K[j][w], K[j][0]) for j, v in y.items()) + z
        g -= sum(lam.get(i, 0) * r.get(w, 0) for i, (_, r, _) in enumerate(rows))
        if g > 0: total += Fraction(cwb(q, n, d, w), q ** k) * g
    return total

def extra_rows(q, n, k, d, u):
    """Additional valid inequalities sum_w r_w A_w / q^k <= rho for a binary [n,k,d] code with d even,
    which we may assume to be even (A. E. Brouwer, The linear programming bound for binary linear codes,
    IEEE Trans. Inform. Theory 39 (1993), 677-680). Returns a list of (label, {w: r_w}, rho).
      (1)    a_{n-e}/A(n,d,e) + a_{n-e+1} + ... + a_n <= 1,                                d = 2e;
      (2,f)  a_{n-e-f}/A(n,d,e+f) + (1 - A(n-e+f,d,e+f)/A(n,d,e+f)) a_{n-e+f} + a_{n-e+f+1} + ... + a_n <= 1;
      (4lo), (4hi): the number |D| of words (including 0) whose weight is divisible by 4 satisfies
             2^(k-1) - 2^t <= |D| <= 2^(k-1) + 2^(t-1), where t is the dimension of a doubly even subcode
             of maximal dimension; t <= tb := max{ j : u(n,j) >= d4 }, d4 = d rounded up to a multiple of 4.
    A(m,d,w) is replaced by an upper bound; the inequalities remain valid. The rows (1) and (2,f) use
    cwbound, the rows (S1) and (S2,f) the same inequalities with cwbound_strong.
      (1x)   a_{n-e} <= s - 1, d = 2e, where s is the smallest odd number with 1 <= n - s e < d: the
             complements of words of weight n-e are disjoint e-sets, so the sum of s such words would
             have weight n - s e.
    For every d (q = 2) also the rows of johnson_rows and johnson71_rows, and for every q the rows of
    dual_rows."""
    rows = dual_rows(q, n, k, d, u)
    if q != 2 or k < 1: return rows
    rows += johnson_rows(n, k, d)
    rows += johnson71_rows(n, k, d)
    if d % 2: return rows
    e = d // 2; N = Fraction(1, 2 ** k)
    for pre, A in (('', lambda m, w: cwbound(2, m, d, w)), ('S', lambda m, w: cwbound_strong(m, d, w))):
        rr = []
        r = {n - e: Fraction(1, A(n, e))}
        for w in range(n - e + 1, n + 1): r[w] = Fraction(1)
        rr.append((pre + '1', r, N))
        for f in range(1, e + 1):
            if n - e - f < d: break
            r = {n - e - f: Fraction(1, A(n, e + f))}
            if n - e + f <= n: r[n - e + f] = 1 - Fraction(A(n - e + f, e + f), A(n, e + f))
            for w in range(n - e + f + 1, n + 1): r[w] = Fraction(1)
            rr.append((f'{pre}2,{f}', r, N))
        if pre == '':
            rows += rr; old = {lab[0:]: (r, rho) for lab, r, rho in rr}
        else:
            rows += [x for x in rr if old.get(x[0][1:]) != (x[1], x[2])]
    s_ = 1
    while n - s_ * e >= d: s_ += 2
    if n - s_ * e >= 1:
        rows.append(('1x', {n - e: Fraction(1)}, (s_ - 1) * N))
    d4 = d + (-d) % 4
    tb = max([j for j in range(0, k + 1) if j == 0 or u(n, j) >= d4])
    if tb <= k - 2:
        D = [w for w in range(4, n + 1, 4)]
        rows.append(('4lo', {w: Fraction(-1) for w in D}, N - Fraction(1, 2) + Fraction(2 ** tb, 2 ** k)))
        rows.append(('4hi', {w: Fraction(1) for w in D}, Fraction(1, 2) + Fraction(2 ** tb, 2 ** (k + 1)) - N))
    return rows

def johnson_rows(n, k, d):
    """Johnson bound as a linear inequality in A_d for a binary linear [n,k,>=d] code
    (S. M. Johnson, A new upper bound for error-correcting codes, IRE Trans. Inform. Theory 8 (1962), 203-207, doi:10.1109/TIT.1962.1057714).
    d = 2e+1: the balls of radius e around the codewords, together with 1/m of the points at distance e+1
    from a codeword and from the code, m = floor(n/(e+1)), are disjoint in total weight, so
        2^(n-k) >= S - binom(d,e) A_d / m,   S = sum_{i<=e} binom(n,i) + binom(n,e+1)/m,
    i.e. A_d >= m (S - 2^(n-k)) / binom(d,e)                                                     (J).
    Moreover A_d <= ad_bound(n,e) by the sharpening of Brouwer and Tolhuizen (johnson.py)          (BT).
    d = 2e+2: puncture at a coordinate where at most the average d A_d / n of the words of weight d
    are nonzero; the [n-1,k,>=2e+1] code gives A_d >= n m' (S' - 2^(n-1-k)) / (d binom(2e+1,e)) with
    m' = floor((n-1)/(e+1)) and S' formed with n-1                                                (J).
    As rows sum_w r_w A_w / 2^k <= rho."""
    from math import comb
    from johnson import ad_bound
    rows = []
    N = Fraction(1, 2 ** k)
    if d % 2:
        e = (d - 1) // 2
        if e < 1 or d > n: return rows
        m = n // (e + 1)
        S = sum(comb(n, i) for i in range(e + 1)) + Fraction(comb(n, e + 1), m)
        if S > 2 ** (n - k):
            rows.append(('J', {d: Fraction(-1)}, -(S - 2 ** (n - k)) * m / comb(d, e) * N))
        rows.append(('BT', {d: Fraction(1)}, ad_bound(n, e) * N))
    else:
        e = (d - 2) // 2
        if e < 1 or d > n: return rows
        m = (n - 1) // (e + 1)
        S = sum(comb(n - 1, i) for i in range(e + 1)) + Fraction(comb(n - 1, e + 1), m)
        if S > 2 ** (n - 1 - k):
            rows.append(('J', {d: Fraction(-1)}, -(S - 2 ** (n - 1 - k)) * n * m / (d * comb(2 * e + 1, e)) * N))
    return rows

def dual_rows(q, n, k, d, u):
    """Upper bounds B_j <= A_q(n,dd,j) for the weight distribution B of the dual code, where dd is the
    lower bound for its minimum distance given by the excluded dual weights (construction Y1, see
    exclusions). With x_w = A_w/q^k and N = q^-k we have B_j = K_j(0) (N + sum_w Kt_j(w) x_w), so the
    rows are  sum_w Kt_j(w) x_w <= cwb(q,n,dd,j)/K_j(0) - N  (label D<j>)."""
    rows = []
    if k < 1 or k >= n: return rows
    _, ZB = exclusions(q, n, k, d, u)
    dd = 1
    while dd in ZB: dd += 1
    K = kraw(q, n); N = Fraction(1, q ** k)
    for j in range(dd, n + 1):
        if j in ZB: continue
        c = cwb(q, n, dd, j)
        if c >= K[j][0]: continue
        rows.append((f'D{j}', {w: Fraction(K[j][w], K[j][0]) for w in range(1, n + 1) if K[j][w]}, Fraction(c, K[j][0]) - N))
    return rows

def _near(n, r, rp):
    """Number of x with d(x,P) = r and d(x,P') < r, where d(P,P') = rp (binary)."""
    return sum(comb_(rp, a) * comb_(n - rp, r - a) for a in range(rp // 2 + 1, min(rp, r) + 1) if 0 <= r - a <= n - rp)

def comb_(a, b):
    from math import comb
    return comb(a, b) if 0 <= b <= a else 0

def johnson71_rows(n, k, d, mmax=64):
    """Johnson's improved bound (S. M. Johnson, IEEE Trans. Inform. Theory 17 (1971), 466-478, Sec. IV and VI)
    as linear inequalities in the weight distribution of a binary linear [n,k,>=d] code C.
    Every point x at distance r < d from C distributes weight 1 equally among the codewords at distance r.
    Fix a codeword P; in a linear code every codeword sees the weight distribution A as distance
    distribution. Let rho = largest r with 2r < d (points within distance rho are closest to one codeword).
      * r <= rho: all binom(n,r) points at distance r from P get weight 1 from P.
      * r > rho: at least C_r = binom(n,r) - sum_{r'} A_{r'} near(n,r,r') points at distance r from P have
        distance r from C, where near counts the points at distance r from P and < r from a codeword P'
        at distance r' (d <= r' <= 2r-1); each lies at distance r from at most R_r = A(n,d,r) codewords,
        so P gets weight >= C_r / R_r from them.
      * r = d/2 (d even) or r = e+1 (d = 2e+1): C_r is exact (C_r = binom(n,r), resp.
        binom(n,e+1) - binom(d,e) A_d), and the number of links from other codewords is exactly
        D = binom(d,d/2) A_d, resp. binom(d+1,e+1) A_{d+1}. Since 1/(1+t) >= (2m-t)/(m(m+1)) for all integers
        t >= 0, m >= 1, P gets weight >= (2m C_r - D)/(m(m+1)) from them (one row for each m).
    For d even we may assume C even (Sec. IV); then the points at odd and at even distance from C are
    counted separately, each 2^(n-1) of them. For d odd all 2^n points are counted.
    Rows: const + sum_w lin_w A_w <= T 2^-k, kept only if const > T 2^-k (otherwise they say nothing),
    labels J71o, J71e, J71a (all points), with suffix ,m for the secant version."""
    from math import comb
    rows = []
    if d < 3 or d > n: return rows
    rho = (d - 1) // 2
    special = d // 2 if d % 2 == 0 else rho + 1
    def sphere_terms(rs):
        const, lin = Fraction(0), {}
        for r in rs:
            if r <= rho:
                const += comb(n, r)
            elif r != special:
                R = cwbound_strong(n, d, r)
                const += Fraction(comb(n, r), R)
                for rp in range(d, min(2 * r - 1, n) + 1):
                    c = _near(n, r, rp)
                    if c: lin[rp] = lin.get(rp, 0) - Fraction(c, R)
        return const, lin
    def special_variants():
        """(label suffix, const, lin) for the term r = special"""
        r = special
        if d % 2 == 0:
            C0, Clin, Dlin = comb(n, r), {}, {d: comb(d, r)}
        else:
            C0, Clin, Dlin = comb(n, r), {d: -comb(d, rho)}, ({d + 1: comb(d + 1, r)} if d + 1 <= n else {})
        R = cwbound_strong(n, d, r)
        out = [('', Fraction(C0, R), {w: Fraction(c, R) for w, c in Clin.items()})]
        for m in range(1, mmax + 1):
            f = Fraction(1, m * (m + 1))
            lin = {w: 2 * m * c * f for w, c in Clin.items()}
            for w, c in Dlin.items(): lin[w] = lin.get(w, 0) - c * f
            out.append((f',{m}', 2 * m * C0 * f, lin))
        return out
    def emit(label, rs, T):
        base_c, base_l = sphere_terms([r for r in rs if r != special])
        variants = special_variants() if special in rs else [('', Fraction(0), {})]
        for suf, c, l in variants:
            const = base_c + c
            lin = dict(base_l)
            for w, v in l.items(): lin[w] = lin.get(w, 0) + v
            bound = Fraction(T, 2 ** k)
            if const <= bound: continue
            sc = Fraction(4 ** k, T)
            rows.append((label + suf, {w: v * sc for w, v in lin.items() if v}, 1 - const * Fraction(2 ** k, T)))
    if d % 2 == 0:
        emit('J71o', [r for r in range(1, d, 2)], 2 ** (n - 1))
        emit('J71e', [r for r in range(0, d, 2)], 2 ** (n - 1))
    else:
        emit('J71a', list(range(0, d)), 2 ** n)
    return rows
