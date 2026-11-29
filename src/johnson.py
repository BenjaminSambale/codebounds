"""Johnson bound for binary linear codes with the sharpening of Brouwer and Tolhuizen.

A. E. Brouwer, L. M. G. M. Tolhuizen, A sharpening of the Johnson bound for binary linear codes and
the nonexistence of linear codes with Preparata parameters, Des. Codes Cryptogr. 3 (1993), 95-98.

Let C be a binary linear [n,k,>=d] code with d = 2e+1 and A_d words of weight d. Then
    2^(n-k) >= s = sum_{i<=e} binom(n,i) + (binom(n,e+1) - A_d binom(d,e)) / m,    m = floor(n/(e+1)),
and A_d is bounded via a_{d,i} <= floor((n-i) a_{d,i+1} / (d-i)) for i = e-1, ..., 0, A_d <= a_{d,0},
starting from a_{d,e} <= floor((n-e)/(e+1)) = a (with n-e = a(e+1)+b, 0 <= b <= e), where
  A. a odd, b >= 1: one may assume a_{d,e} <= a-1 (adding a parity check and puncturing again);
  B. a even: binom(d,e) A_d <= (a-1) binom(n,e) + A(n,d,e+b) binom(b+e,e).
"""
from math import comb
from fractions import Fraction
from functools import lru_cache
from lpbound import cwbound_strong

def ad_bound(n, e):
    d = 2 * e + 1
    a, b = divmod(n - e, e + 1)
    top = a - 1 if (a % 2 == 1 and b >= 1) else a
    v = top
    for i in range(e - 1, -1, -1):
        v = ((n - i) * v) // (d - i)
    if a % 2 == 0:
        v = min(v, ((a - 1) * comb(n, e) + cwbound_strong(n, d, e + b) * comb(b + e, e)) // comb(d, e))
    return v

def excluded(n, k, d):
    """True if the bound above shows that there is no binary linear [n,k,>=d] code (d odd)."""
    e = (d - 1) // 2
    if d % 2 == 0 or e < 1 or d > n: return False
    m = n // (e + 1)
    rest = max(0, comb(n, e + 1) - ad_bound(n, e) * comb(d, e))
    s = sum(comb(n, i) for i in range(e + 1)) + Fraction(rest, m)
    return s > 2 ** (n - k)

@lru_cache(maxsize=None)
def johnson_ub(n, k):
    """Smallest odd d excluded by excluded(n,k,d), minus 1; None if there is none."""
    for d in range(3, n + 1, 2):
        if excluded(n, k, d): return d - 1
    return None
