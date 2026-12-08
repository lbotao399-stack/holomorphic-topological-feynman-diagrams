"""Closed form of the q=3 wheel periods Phi(a,b) (histogram (N_0,N_1)=(a,b)).

Phi(a,b) = sum_{s>=2} M_3(s) F_{a,b}(s),  M_3(s) = s^2 (s^2-1)/12,
F_{a,b}(s) = sum of the left residues (w=0,1) of w^-a (w-1)^-b (s-w)^-a (s+1-w)^-b.

Closed form (a,b>=1, N=a+b>=4):
  Phi(a,b) = [x^(a-1) y^(b-1)] ( g_0(sig) + sum_{w=3,odd}^{2N-5} g_w(sig) zeta(w) )
             + binom(2N-2,N-1)/12 * zeta(2N-5),
  sig = sqrt((1+x+y)^2 - 4xy),
  g_0 = -(2 sig - 1)(sig + 1)/12,
  g_w = sig (sig^2-1)/6 * [ (sig-1)^(w-1) - sig^(w-1) ].
Output convention: dict weight -> Fraction, weight 0 = rational part.
"""
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache


@lru_cache(maxsize=None)
def sig_coeff(j, a1, b1):
    """[x^a1 y^b1] sigma^j for j>=-1, by x=u(1+v), y=v(1+u), sigma=1+u+v, Jacobian sigma:
    = [u^a1 v^b1] (1+u+v)^(j+1) (1+u)^(-b1-1) (1+v)^(-a1-1)."""
    J = j + 1
    tot = 0
    for i in range(a1 + 1):
        for k in range(b1 + 1):
            if i + k > J:
                continue
            mult = factorial(J) // (factorial(i) * factorial(k) * factorial(J - i - k))
            tot += mult * (-1) ** (a1 - i + b1 - k) * comb(b1 + a1 - i, a1 - i) * comb(a1 + b1 - k, b1 - k)
    return tot


def pmul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


@lru_cache(maxsize=None)
def g_poly(w):
    """coefficient list (low degree first) of g_w as a polynomial in sigma"""
    if w == 0:
        return (F(1, 12), F(-1, 12), F(-2, 12))
    br = [F(0)] * (w - 1)
    for i in range(w - 1):                      # (s-1)^(w-1) - s^(w-1), degree w-2
        br[i] = F(comb(w - 1, i) * (-1) ** (w - 1 - i))
    return tuple(pmul([F(0), F(-1, 6), F(0), F(1, 6)], br))


def coef_g(w, a, b):
    return sum((c * sig_coeff(j, a - 1, b - 1) for j, c in enumerate(g_poly(w)) if c), F(0))


def Phi(a, b):
    """closed form; requires a,b>=1, a+b>=4"""
    assert a >= 1 and b >= 1 and a + b >= 4
    N = a + b
    out = {}
    r = coef_g(0, a, b)
    if r:
        out[0] = r
    for w in range(3, 2 * N - 4, 2):
        c = coef_g(w, a, b)
        if w == 2 * N - 5:
            c += F(comb(2 * N - 2, N - 1), 12)
        if c:
            out[w] = c
    return out


def Phi_radial(N):
    """Phi(N,0) = binom(2N-2,N-1)/12 (zeta(2N-5) - zeta(2N-3)), N>=4"""
    c = F(comb(2 * N - 2, N - 1), 12)
    return {2 * N - 5: c, 2 * N - 3: -c}


def T(n):
    """unordered histograms (x>=y>=1) occurring for W_n at q=3, besides (n,0)"""
    return [(x, y) for x in range(1, n + 1) for y in range(1, x + 1) if x + y >= max(n + 1, 4)]
