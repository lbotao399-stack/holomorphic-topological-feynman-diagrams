"""Circular finite parts for the normalized integral of a z derivative.

boundary(i,j,k,l,r,n,p,q) integrates d^2 z / pi times the derivative of
    z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n Lx^p Ly^q
with b=conjugate(z), F=P01-P10=4iD, Lx=log|z|^2, Ly=log|1-z|^2.
Delete |Im z| < delta, |z| < eps, |z-1| < eps and |z| > 1/eps, then
take the constant term first in delta, then in eps. All results are rational.
The integer powers i,j,k,l may be negative. The powers r,n,p,q are nonnegative.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb
from operator import index

_ZERO = Fraction(0)


@lru_cache(maxsize=None)
def _series(j, h, a):
    """Expandable coefficient list for (1-x)^j Li2(x)^h log(1-x)^a."""
    return [Fraction(int(h == a == 0))]


def _coeff(j, h, a, m):
    """Use (1-x) d/dx. The only term at the same m lowers h."""
    if m < h+a or (h == a == 0 and 0 <= j < m):
        return _ZERO
    row = _series(j, h, a)
    while len(row) <= m:
        u = len(row)
        value = (u-1-j)*row[-1]
        if a:
            value -= a*_coeff(j, h, a-1, u-1)
        if h:
            value += h*(_coeff(j, h-1, a+1, u-1) - _coeff(j, h-1, a+1, u))
        row.append(value/u)
    return row[m]


@lru_cache(maxsize=None)
def _distribute(n, q):
    return tuple((h, a, (-1)**(n-h)*comb(n,h)*comb(q,a))
                 for h in range(n+1) for a in range(q+1))


@lru_cache(maxsize=131072)
def _coefficient(j, l, n, q, u, v):
    """The two dilogarithms enter with opposite signs, the logs with equal signs."""
    if (j,u) > (l,v):
        return (-1)**n * _coefficient(l,j,n,q,v,u)
    total = _ZERO
    for h, a, factor in _distribute(n,q):
        if h+a <= u and n+q-h-a <= v:
            x = _coeff(j,h,a,u)
            if x:
                y = _coeff(l,n-h,q-a,v)
                if y:
                    total += factor*x*y
    return total


@lru_cache(maxsize=65536)
def _weights(i,k,r):
    """Twice the averaged contour residue, indexed by the extra z power u."""
    d = r-1-i-k
    if not r:
        return ((-i,2),) if i <= 0 and k <= -1 else ()
    # At radial degree zero the angular integrand is t^(2a-1)/(t^2-1)^r,
    # a=i+u. Series inside and outside |t|=1 are averaged at the poles.
    return (tuple((u, (-1)**r * comb(r-1-i-u,r-1))
                  for u in range(min(-i,d)+1)) +
            tuple((u, comb(i+u-1,r-1)) for u in range(max(0,r-i),d+1)))


@lru_cache(maxsize=131072)
def _zero(i,j,k,l,r,n,q):
    d = r-1-i-k
    if d < n+q or (i > 0 and k >= 0):
        return _ZERO
    # Drop log|z|^2 at the radial constant term. Then
    # F = 2(Li2(z)-Li2(b)), Ly = log(1-z)+log(1-b).
    total = _ZERO
    for u, weight in _weights(i,k,r):
        c = _coefficient(j,l,n,q,u,d-u)
        if c:
            total += weight*c
    if not total:
        return _ZERO
    total *= 1 << n
    return (-total if (j+l)&1 else total)/2


def parts(i,j,k,l,r,n=0,p=0,q=0):
    """Return the three counterclockwise circle terms (c0, c1, cinf)."""
    i,j,k,l,r,n,p,q = map(index,(i,j,k,l,r,n,p,q))
    if min(r,n,p,q) < 0:
        raise ValueError('r,n,p,q must be nonnegative')
    c0 = c1 = cinf = _ZERO
    if not p:
        c0 = _zero(i,j,k,l,r,n,q)
        # z -> 1/z. The reversed orientation cancels the minus in db.
        # At the constant term Lx vanishes, Ly remains unchanged, F flips.
        cinf = _zero(r-i-j,j,r-k-l-2,l,r,n,q)
        if (r+j+l+n)&1:
            cinf = -cinf
    if not q:
        # z -> 1-z. The differential, z-b and F all change sign.
        c1 = _zero(j,i,l,k,r,n,p)
        if (1+i+j+k+l+r+n)&1:
            c1 = -c1
    return c0,c1,cinf


@lru_cache(maxsize=131072)
def boundary(i,j,k,l,r,n=0,p=0,q=0):
    """Normalized integral of the z derivative in the stated finite-part order."""
    c0,c1,cinf = parts(i,j,k,l,r,n,p,q)
    return cinf-c0-c1
