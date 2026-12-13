"""Exact one-loop triangle functions at positive integer powers in dimension 2q.

Finite vertices 0, 1, z carry powers u, v, w. A = |z|², B = |1-z|²,
U = log A, V = log B and T = (P01-P10)/(z-zbar) is the unit triangle.
Every returned value is p/(A**a B**b D**d) with D = (z-zbar)**2.
"""
from collections import namedtuple
from functools import lru_cache
from math import comb, factorial as fac

from flint import fmpq as Q, fmpq_mpoly_ctx


ctx = fmpq_mpoly_ctx.get(('a', 'b', 'u', 'v', 't'))
A, B, U, V, T = ctx.gens()
D = (1-A-B)**2 - 4*A*B
Rat = namedtuple('Rat', 'p a b d')


def norm(p, a=0, b=0, d=0):
    """Cancel each possible denominator factor by exact polynomial division."""
    if not p:
        return Rat(p, 0, 0, 0)
    if min(a, b, d) < 0:
        p *= A**max(0, -a) * B**max(0, -b) * D**max(0, -d)
        a, b, d = max(a, 0), max(b, 0), max(d, 0)
    out = []
    for var, n in ((A, a), (B, b), (D, d)):
        while n:
            quotient, remainder = divmod(p, var)
            if remainder:
                break
            p = quotient
            n -= 1
        out.append(n)
    return Rat(p, *out)


def seed(q):
    """All three finite powers equal q-1. Invert about z and take Gaussian moments."""
    n = q-3
    result = ctx.constant(0)
    for j in range(n+1):
        coefficient = Q(comb(n, j)*fac(q+n-1)*fac(q-3-j), fac(q+n-1-j)*fac(q-2)**2)
        for k in range(n-j+1):
            for l in range(n-j-k+1):
                m = n-j-k-l
                beta = Q(fac(j+l+m)*fac(j+k+m), fac(2*j+k+l+2*m+1))
                result += coefficient * comb(n-j, k) * comb(n-j-k, l) * (-1)**m * A**k * B**l * beta
    return norm(result, q-2, q-2)


def partial(value, axis):
    """Return the A or B derivative with a predictable common denominator."""
    p, a, b, d = value
    x, y, logx, logy, r = (A, B, U, V, a) if axis == 0 else (B, A, V, U, b)
    numerator = (x*p.derivative(axis) + p.derivative(2+axis) - r*p)*D - d*x*D.derivative(axis)*p
    numerator += p.derivative(4)*(x*(1+y-x)*T + 2*x*logx + (1-x-y)*logy)
    return Rat(numerator, a + (axis == 0), b + (axis == 1), d+1)


@lru_cache(None)
def star(q, u, v, w):
    """Evaluate the convergent star with measure d^(2q)x/pi^q."""
    t = 2*q-u-v-w
    if q < 2 or max(u, v, w, t) >= q or min(u, v, w) <= 0:
        raise ValueError('Expected positive convergent powers below q.')
    if q == 2:
        return Rat(T, 0, 0, 0)
    if u == v == w == q-1:
        return seed(q)
    if t == q-1:
        if w < q-1:
            p, a, b, d = star(q, u, v, t)
            # Kelvin inversion at z followed by rescaling the hubs to unit distance.
            return norm(p.compose(B, A, V, U, T), b+u+w-q, a+v+w-q, d)
        # Kelvin inversion at 0. The substitution is A -> 1/A and B -> B/A.
        p, a, b, d = star(q, t, v, w)
        p = p.compose(A, B, -U, V-U, T)
        degree = int(p.total_degree())
        r = ctx.from_dict({(degree-int(i)-int(j)+int(m), j, k, l, m): c
                           for (i, j, k, l, m), c in p.terms()})
        return norm(r, degree+w-a-b-2*d, b, d)
    # Differentiate with respect to one squared separation. Each step
    # raises the dimension by two and both incident powers by one.
    if min(u, w) >= 2 and v <= q-2:
        value = star(q-1, u-1, v, w-1)
        r, a, b, d = partial(value, 0)
        return norm(-r*Q(1, (u-1)*(w-1)), a, b, d)
    if min(v, w) >= 2 and u <= q-2:
        value = star(q-1, u, v-1, w-1)
        r, a, b, d = partial(value, 1)
        return norm(-r*Q(1, (v-1)*(w-1)), a, b, d)
    if min(u, v) < 2 or w > q-2:
        raise ArithmeticError('No lower-dimensional triangle for these powers.')
    value = star(q-1, u-1, v-1, w)
    p, a, b, d = value
    # Homogeneity supplies the derivative with respect to the hub separation.
    r = (partial(value, 0).p + partial(value, 1).p - (q+1-u-v-w)*D*p) * Q(1, (u-1)*(v-1))
    return norm(r, a, b, d+1)
