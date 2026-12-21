"""Finite angular master and the seven coefficients of interval_static.py.

P represents pi^2, T represents zeta(3), and L represents log(2).
The expansion is carried out modulo z^3.
"""

from functools import cache
from math import comb, prod
from math import factorial as fac

import sympy as s

Q = s.Rational
P, T, L = s.symbols("P T L")


class Jet:
    def __init__(self, a, b=0, c=0):
        if isinstance(a, Jet):
            self.v = a.v
        else:
            self.v = [s.expand(v) for v in (a, b, c)]

    def __add__(self, x):
        return Jet(*(a + b for a, b in zip(self.v, Jet(x).v)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*[-v for v in self.v])

    def __sub__(self, x):
        return self + -Jet(x)

    def __rsub__(self, x):
        return Jet(x) + -self

    def __mul__(self, x):
        a, b, c = self.v
        r, t, z = Jet(x).v
        return Jet(a * r, a * t + b * r, a * z + b * t + c * r)

    __rmul__ = __mul__

    def __truediv__(self, x):
        a, b, c = Jet(x).v
        return self * Jet(1 / a, -b / a**2, b**2 / a**3 - c / a**2)

    def __rtruediv__(self, x):
        return Jet(x) / self

    def __pow__(self, k):
        if not k:
            return Jet(1)
        if k < 0:
            return 1 / self ** (-k)
        return self * self ** (k - 1)

    def __getitem__(self, k):
        return self.v[k]


z = Jet(0, 1)


@cache
def H(k, j=1):
    return sum(Q(1, n**j) for n in range(1, k + 1))


@cache
def h(k):
    return Q(fac(2 * k), 4**k * fac(k))


@cache
def psi(k):
    return 2 * H(2 * k) - H(k) - 2 * L


@cache
def trig(k):
    return P / 2 - 4 * H(2 * k, 2) + H(k, 2)


def logjet(v, a, b):
    return Jet(v, a * v, (a * a + b) * v / 2)


def mu(d, a):
    # d + z/2; E t^(2*a*(d+z/2)) over (1-t^2)^(d+z/2)
    n = d + 1
    m = d * a
    k = (a + 1) * d + 1
    return logjet(
        h(n) * h(m) / h(k),
        (psi(n) + a * psi(m) - (a + 1) * psi(k)) / 2,
        (trig(n) + a * a * trig(m) - (a + 1) ** 2 * trig(k)) / 4,
    )


def njet(end):
    """Contact square by incomplete beta reduction to m=1+z/2."""
    m = 1 + z / 2
    r = (
        2 * (4 * m + 1) * mu(1, 1)
        - 1
        + z * z / 4 * (Q(1, 3) + 12 * (Q(7, 8) * T - 1 - Q(1, 27)))
    )
    for k in range(1, end):
        d = k + z / 2
        m = d + 1
        p = mu(k, 2)
        r = (
            (m + Q(1, 2))
            / m
            * (m / (2 * (2 * m - 1))) ** 2
            * (
                (2 * d - 1) * r / (2 * d)
                + (
                    (10 * d + 1) * (3 * d + Q(1, 2)) / (2 * d + 1) / d
                    - 4 * (4 * d + 1) / (6 * d + 3)
                )
                * p
            )
        )
    return r


def jsquare(d):
    """Principal-value square at integral m=d."""
    x = s.Symbol("x")
    v = s.Poly(1 - x * x, x)
    p = sum((-1) ** i * Q(comb(d - 1, i), d + i) * v**i for i in range(d)) * 4**d * d
    w = (v ** (d - 1)).integrate()
    u = 4 * d * (s.Poly(w(1), x) - w)
    n = (u - v**d * p).exquo(s.Poly((1 - x) ** d, x))
    num = (n * n * s.Poly((1 - x) ** d, x)).shift(-1)
    r = s.Integer(0)
    for (k,), a in num.terms():
        j = k - d + 1
        r += a * (L if not j else (s.Integer(2) ** j - 1) / j)
    return 2 * h(d + 1) / fac(d) * r


@cache
def constants():
    g0 = -fac(26) / h(14) / h(13)
    a = H(26) + psi(14) / 2 - 3 * psi(13) / 2 - 2 * L
    b = P / 12 + (P / 6 - H(26, 2)) - trig(14) / 4 - 9 * trig(13) / 4
    g = logjet(g0, a, b)
    K = 2 - z * z * P / 6
    n = njet(13)
    J = jsquare(13)
    M = z * z * 3 * J * P - K * K * n * 4**26
    # This entry occurs only with coefficient divisible by z^2 at the output.
    Z = (4**13 * 13) ** 2 * prod(Q(1 + 2 * i, 29 + 2 * i) for i in range(24))
    H0 = 1 - z * z * P / 6
    V = Jet(H(25), P / 6 - H(25, 2), H(25, 3) - T)
    # all channels rescaled by 4^-z*pi^2
    e = Jet(1, -2 * L, 2 * L**2)
    return [e * P, g, g * H0, g * V, g * K, e * (Z * P), M]


def finite(row):
    """Finite coefficient after stripping pi^3, before symmetry and Wilson factors."""
    assert not row[5][0] and not row[5][1]
    x = Jet(0)
    for y, r in zip(constants(), row):
        x += y * Jet(*(Q(str(r[j])) for j in range(3)))
    assert not x[0] and not x[1]
    X = h(13) ** 2 * (-(Q(4) ** 13) * fac(13) / fac(26)) / fac(26)
    return s.expand(x[2] * X**2)
