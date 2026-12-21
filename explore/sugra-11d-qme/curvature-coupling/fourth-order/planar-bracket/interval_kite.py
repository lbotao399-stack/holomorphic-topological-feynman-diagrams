"""K4 periods with an extra inverse ring length and one half-index.

The cut half-index is q-n on the edge opposite the shared ring edge e.
Return the two coefficients of pi and pi cubed. See interval_collision.md.
"""

from fractions import Fraction as F
from functools import cache
from math import factorial, prod

from flint import fmpq_poly as Poly

Z = Poly([0, 1])
ONE = Poly([1])
ZERO = Poly()


@cache
def gamma(t):
    """Gamma(t+1/2)/sqrt(pi)."""
    if t < 0:
        return F((-4) ** (-t) * factorial(-t), factorial(-2 * t))
    return F(factorial(2 * t), 4**t * factorial(t))


@cache
def inv(c, a, w):
    return Poly([(-a) ** i * c ** (w - i - 1) for i in range(w)], c**w)


@cache
def bubble(d, a, b, w):
    """G(a,b)/G(1,1) in dimension d+z."""
    if a > b:
        return bubble(d, b, a, w)
    if b == 1:
        return ONE
    j = b - 1
    return (
        bubble(d, a, j, w)
        * Poly([2 * (a + j) - d, -1])
        * Poly([d - a - j - 1, 1])
        * inv(d - 2 * j - 2, 1, w)
        / j
    ).truncate(w)


@cache
def shift(d, i, n, w):
    """Shifted terminal bubble divided by the common pole factor."""
    if i == 1:
        if n == 1:
            return ONE
        return (shift(d, 1, n - 1, w) * inv(1 - n, 1, w)).truncate(w)
    j = i - 1
    return (
        shift(d, j, n, w)
        * Poly([j - n, 1])
        * Poly([d + 2 * n - 2 * j - 2, -1])
        * inv(d - 2 * j - 2, 1, w)
        / j
    ).truncate(w)


@cache
def poch(a, b, k, w, invert=False):
    # (a+bz)_k without zero factors bz
    if k < 0:
        return poch(a + k, b, -k, w, not invert)
    if k == 0:
        return ONE
    t = a + k - 1
    factor = (Poly([t, b]) if not invert else inv(t, b, w)) if t else ONE
    return (factor * poch(a, b, k - 1, w, invert)).truncate(w)


@cache
def corr(d, n, w):
    """Rational part of the extra transverse bubble, prior to the Pochhammers."""
    m = d // 2
    x = poch(1, 1, d - 1, w)
    for j, t, neg in (
        (m + n - 1, -1, False),
        (m - n, 3, False),
        (m, 1, True),
        (m - 1, 1, True),
    ):
        for i in range(j):
            q = 2 * i + 1
            x = (x * (inv(q, t, w) if neg else Poly([q, t]))).truncate(w)
    return x * 2


@cache
def mixed(d, a, b, c, h, e):
    """Integer kite indices in order k, p-k, l, p-l, k-l."""
    assert d >= 5 and d % 2 == 1
    assert min(a, b, c, h, e) > 0

    a, b, c, h = min((a, b, c, h), (b, a, h, c))
    x, y, z = solve(d, a, b, c, h, e, 3)
    m = d // 2
    n = a + b + c + h + e - d - 1
    assert 1 <= n <= m
    assert x[0] == 0 and y[0] + z[0] == 0 and y[1] + z[1] == 0, (a, b, c, h, e, x, y, z)
    base = prod(factorial(j - 1) for j in (a, b, c, h, e)) * gamma(m - n) / gamma(m)
    upper = gamma(-m) * gamma(m) ** 2 / factorial(d - 1)
    lower = gamma(m - 1) ** 2 * gamma(1 - m) / factorial(d - 3)
    r = gamma(m - 1) * factorial(n - 1) / (gamma(m + n - 1) * gamma(m - n))
    return (
        base * upper * r * F(str(y[2] + z[2])),
        base * upper * (lower * F(str(x[1])) + r * F(str(z[0])) / 3),
    )


@cache
def solve(d, a, b, c, h, e, w):
    """Taylor coefficients of z times the three master coefficients.

    Keep one extra order before division by a vanishing recurrence pivot.
    The last assertion checks the simple pole bound on every visited state.
    """
    if not e:
        if not c or not h:
            return ZERO, ZERO, ZERO
        return (Z * bubble(d + 2, a, b, w) * bubble(d, c, h, w)).truncate(w), ZERO, ZERO
    if not h and c:
        return solve(d, b, a, h, c, e, w)
    n = a + b + c + h + e - d - 1
    if not c and not b:
        if not h:
            return ZERO, ZERO, ZERO
        return ZERO, (Z * bubble(d + 2, a, e, w) * shift(d, h, n, w)).truncate(w), ZERO
    if not c and not h:
        # l integral has a transverse mass. Gamma reflection gives the sign.
        A = a - n
        B = b - n
        p = 1 + int(A > 0) + int(B > 0) - int(A + B > 0)
        assert p >= 0
        co = corr(d, n, w) * ((-1) ** (e - 1))
        co = (
            co * poch(0, 1, A, w) * poch(0, 1, B, w) * poch(0, 2, A + B, w, True)
        ).truncate(w)
        co /= (
            factorial(a - 1)
            * factorial(b - 1)
            * factorial(e - 1)
            * (2 if A + B > 0 else 1)
        )
        return ZERO, ZERO, co.left_shift(p).truncate(w)
    if not c:
        # Lower loop integration by parts in l-p.
        pole = d - 2 * h - e
        end = w + (not pole)
        u = solve(d, a, b, c, h - 1, e + 1, end)
        v = solve(d, a, b - 1, c, h, e + 1, end)
        numer = [e * (x - y) for x, y in zip(u, v)]
    else:
        # Higher loop integration by parts in k-l.
        pole = d + 2 - a - b - 2 * e
        end = w + (not pole)
        r = solve(d, a + 1, b, c, h, e - 1, end)
        s = solve(d, a + 1, b, c - 1, h, e, end)
        t = solve(d, a, b + 1, c, h, e - 1, end)
        u = solve(d, a, b + 1, c, h - 1, e, end)
        numer = [a * (R - S) + b * (T - U) for R, S, T, U in zip(r, s, t, u)]
    if pole:
        return tuple((p * inv(pole, 1, w)).truncate(w) for p in numer)
    assert all(not p[0] for p in numer), (a, b, c, h, e, w, numer)
    return tuple(p.right_shift(1) for p in numer)
