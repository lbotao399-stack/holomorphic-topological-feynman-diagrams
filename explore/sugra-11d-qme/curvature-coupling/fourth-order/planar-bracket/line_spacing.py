"""Relative shifts of Moyal zeros from the single-mode commutator and the Wilson terms."""

from fractions import Fraction as F
from math import ceil, factorial, floor
from pathlib import Path
import sys
import sympy as sp

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import resonance


def odd(j):
    return sum(F(1, 2 * l + 1) for l in range(j))


def area_coefficients(N):
    cases = {}
    for row in (here / "line_moments.log").read_text().splitlines():
        if row.startswith("k "):
            _, k, _, *_, val = row.split()
            k = int(k)
            cases[k] = 4**k * factorial(2 * k + 1) * F(val)
    a = [F(0)]
    total = F(0)
    for k in range(1, N + 1):
        h = odd(k)
        beta = h / (2 * k) + (h - 1) / (2 * (k + 1))
        area = F(k - 1, 9) - F(1, 2) + beta
        assert beta == h / (2 * k) + odd(k + 1) / (2 * (k + 1)) - F(1, 2 * k + 1)
        total += beta
        a.append(a[-1] + area)
        assert a[-1] == F(k * (k - 1), 18) - F(k, 2) + total
        assert abs(area) < 2 * k and abs(a[-1]) <= 2 * k * k
        if k in cases:
            assert a[-1] == cases[k]
    assert a[:4] == [0, 0, 0, F(2, 45)]
    print(
        "line triangles matched", len(cases), "first and last", min(cases), max(cases)
    )
    return a


def pi_bounds():
    def atan(q, n):
        return sum(F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(n))

    lo = 16 * atan(5, 56) - 4 * atan(239, 19)
    hi = 16 * atan(5, 57) - 4 * atan(239, 20)
    D = 10**74
    a, b = F(floor(lo * D), D), F(ceil(hi * D), D)
    assert 3 < a < lo < hi < b < F(22, 7)
    return a, b


def bound(n, values):
    a, b = pi_bounds()
    N = len(values)
    lower = upper = F(0)
    for k, t in enumerate(values):
        c = F((-1) ** (n + 1 + k), factorial(2 * k + 1)) * t
        lower += c * (n * (a if c > 0 else b)) ** (2 * k)
        upper += c * (n * (b if c > 0 else a)) ** (2 * k)
    x = F(22 * n, 7)
    ratio = F((N + 1) ** 2, N * N) * x * x / ((2 * N + 2) * (2 * N + 3))
    assert ratio < 1
    error = F(2 * N * N, factorial(2 * N + 1)) * x ** (2 * N) / (1 - ratio)
    return lower - error, upper + error


def shifts():
    N = 68
    values = area_coefficients(N)
    bulk = {}
    for row in (here / "resonance.log").read_text().splitlines():
        if row.startswith("root "):
            _, n, exp, _, _, _, u, v = row.split()
            scale = 10 ** int(exp[3:])
            bulk[int(n)] = F(int(u), scale), F(int(v), scale)
    assert sorted(bulk) == list(range(1, 9))
    prev = F(-1)
    for n, (A, B) in sorted(bulk.items()):
        l, h = bound(n, values)
        low, high = floor(l * 10**18), ceil(h * 10**18)
        assert high - low == 1 and prev < l < h < F(7, 24)
        assert (
            (B < 0 and h < 0 and B - l < 0)
            if n == 1
            else (A > 0 and l > 0 and A - h > 0)
        )
        prev = h
        print(
            "harmonic",
            n,
            "line times 10^18",
            low,
            high,
            "intervals times 10^12",
            floor((A - h) * 10**12),
            ceil((B - l) * 10**12),
        )


def weighted():
    x = sp.Symbol("x")

    # Integral of x^(2j-1) arctanh x on the unit interval.
    def integral(p):
        f = sp.Poly(p, x)
        value = 0
        for (d,), c in f.terms():
            j = (d + 1) // 2
            assert 2 * j == d + 1
            value += c * odd(j) / (2 * j)
        return value

    a = area_coefficients(40)
    t = sp.Symbol("t")
    # Coefficient of r in the logarithm of the oscillatory line multiplier divided by sin t.
    y = (
        sp.series(
            sum(
                (-1) ** k * t ** (2 * k + 1) * a[k] / factorial(2 * k + 1)
                for k in range(1, 13)
            )
            / sp.sin(t),
            t,
            0,
            25,
        )
        .removeO()
        .expand()
    )
    for k in range(1, 13):
        # Sum sin(pi n (1-x))/(pi n)^(2k+1).
        s = sp.expand(
            (-1) ** (k + 1)
            * 2 ** (2 * k)
            * sp.bernoulli(2 * k + 1, (1 - x) / 2)
            / factorial(2 * k + 1)
        )
        q = sp.cancel(s / (1 - x**2))
        zeta = (
            (-1) ** (k + 1) * 2 ** (2 * k - 1) * sp.bernoulli(2 * k) / factorial(2 * k)
        )
        result = (
            sp.Rational(7, 24) * zeta
            - integral(q * (1 + x**2))
            + sp.integrate(x * q, (x, 0, 1))
        )
        assert result == y.coeff(t, 2 * k) / 2 + (sp.Rational(1, 144) if k == 1 else 0)
        if k <= 3:
            print("line sum divided by pi power", 2 * k, result)
    assert F(1, 80) - F(1, 144) == F(1, 180)
    print("logarithmic checks", 12, "interval sum divided by pi^2", F(1, 180))


def shape():
    a, b, u, v, h, z = sp.symbols("a b u v h z")
    c = 1 - a - b
    y = [
        sp.sympify(
            str(resonance.geom(row)),
            locals={"a": a, "b": b, "u": u, "v": v, "w": h, "z": z},
        )
        for row in resonance.plan + resonance.nonp
    ]
    assert len(y) == 14
    s = sp.Rational(1, 2)
    w = sp.Symbol("w")
    # The two boundary derivatives are taken at fixed active conductances.
    corner = y[4].subs(h, 1 - w - z)
    assert corner.diff(w).subs({a: s, b: 0, v: s}) == -sp.Rational(1, 4)
    assert corner.diff(z).subs({a: s, b: 0, v: s}) == sp.Rational(1, 4)
    for j in [10, 12]:
        assert sp.expand(y[j].subs({a: s, b: 0, u: 1, z: 0}) - s) == 0
        assert y[j].diff(u).subs({a: s, b: 0, u: 1, z: 0, v: s}) == sp.Rational(1, 4)
        assert y[j].diff(z).subs({a: s, b: 0, u: 1, z: 0, v: s}) == -sp.Rational(1, 4)
    coord = (u, v, z, a, b)
    center = dict(zip(coord, [s, s, s, sp.Rational(1, 3), sp.Rational(1, 3)]))
    assert y[10].subs(center) == sp.Rational(1, 4)
    assert not any(y[10].diff(k).subs(center) for k in coord)
    det = sp.hessian(y[10], coord).subs(center).det()
    assert det
    print("boundary derivatives checked, interior Hessian determinant", det)
    r, x = sp.symbols("r x")
    g = ((1 + r) ** 2 + 1) / (r * (2 + r))
    assert not sp.cancel(g / (1 + r) ** 2 - 1 / r + 1 / (r + 2) + 1 / (r + 1) ** 2)
    assert not sp.cancel(g - 1 - 1 / r + 1 / (r + 2))
    assert not sp.cancel(
        x * (1 + r * r) / (1 - r * r) * (1 / (1 - x * x) - 1 / (1 - r * r * x * x))
        - x**3 * (1 + r * r) / ((1 - r * r * x * x) * (1 - x * x))
    )
    print("bulk, line, interval limits", F(3, 8), F(7, 24), F(3, 8) - F(7, 24))
    print(
        "Wilson fractions at fixed sigma2, high zeros and positive area",
        1 - F(7, 24) / F(3, 8),
        1 - F(1, 18) / F(1, 10),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    shifts()
    weighted()
    shape()
