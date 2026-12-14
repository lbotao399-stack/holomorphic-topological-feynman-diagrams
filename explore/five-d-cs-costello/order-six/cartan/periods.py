"""Adjacent two-period reduction. Rational Hermite coefficients and residue controls."""

from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path
import json

import sympy as sp

here = Path(__file__).resolve().parent


def radial():
    s, n, t, z = sp.symbols("s n t z")
    # Divide the Gauss equation and the t derivative by the Euler integrand.
    ode = (
        z * (1 - z) * s * (s + 1) * (t / (1 - z * t)) ** 2
        + (2 * s - (s + n + 1) * z) * s * t / (1 - z * t)
        - s * n
    )
    div = -s * (
        (n - 2 * s * t) / (1 - z * t) + (s + 1) * z * t * (1 - t) / (1 - z * t) ** 2
    )
    assert sp.cancel(ode - div) == 0
    # Check the shifted recurrence in powers of 1-z.
    k = sp.symbols("k")
    assert sp.expand(-k * (k - 1) - (s + n + 1) * k - s * n + (k + s) * (k + n)) == 0
    assert sp.expand(k * (k - 1) + (n + 1 - s) * k - k * (k + n - s)) == 0
    powers = [
        (i, j, k)
        for i in range(7)
        for j in range(7)
        for k in range(7)
        if i + j + k <= 11
    ]
    for m in powers:
        a = Q(9, 2) - sum(m)
        assert a.denominator == 2
        assert min(sum(m) - i + 1 + a for i in m) >= Q(-1, 2)
    assert len(powers) == 259
    return len(powers)


def local(a, power, length):
    # (t+a)^(-power) through t^(length-1).
    return [
        (-1) ** j * comb(power + j - 1, j) / a ** (power + j) for j in range(length)
    ]


def mul(a, b, size):
    return [
        sum(a[i] * b[j - i] for i in range(j + 1) if i < len(a) and j - i < len(b))
        for j in range(size)
    ]


def hermite(shifts, power):
    """Return the two coefficients for y^power / ((y+a)^6(y+b)^6(y+c)^5)."""
    a, b, c = shifts
    orders = (6, 6, 5)
    const = Q(0)
    slope = Q(0)
    primitive = []
    for shift, n in zip(shifts, orders):
        h = [Q(1)] if power == 0 else [-shift, Q(1)]
        others = []
        for z, k in zip(shifts, orders):
            if z != shift:
                others.append(z - shift)
                h = mul(h, local(z - shift, k, n), n)
        # P=t^3+second*t^2+first*t in t=y+shift
        first, second = prod(others), sum(others)
        h += [Q(0), Q(0)]
        for j in range(n):
            m = n - j
            coeff = h[j] / ((Q(1, 2) - m) * first)
            primitive.append((shift, m, coeff))
            h[j + 1] -= coeff * (1 - m) * second
            h[j + 2] -= coeff * (Q(3, 2) - m)
        const += h[n] + h[n + 1] * (shift - a)
        slope += h[n + 1]
    inverse = slope * (b - a) * (c - a)
    primitive.append((a, 1, 2 * slope))
    # Multiply by the degree 17 denominator to get polynomials of degree <=18.
    for y in map(Q, range(19)):
        P = prod(y + u for u in shifts)
        D = P * sum(1 / (y + u) for u in shifts)
        total = const + inverse / (y + a)
        total += sum(
            v * (D / 2 - m * P / (y + u)) / (y + u) ** m for u, m, v in primitive
        )
        assert total == y**power / prod((y + u) ** n for u, n in zip(shifts, orders))
    return const, inverse


def checks(c):
    x, y = sp.symbols("x y")
    V = sp.Integer(c["constant"][1][0])
    A, C, *B = [
        sum((c["constant"][i][j] + y * c["linear"][i][j]) * x**i for i in range(2)) / V
        for j in range(5)
    ]
    assert sp.expand(A.diff(x) - 1) == sp.expand(A.diff(y) - 1) == 0
    p = [sp.cancel(A.subs(x, -u.subs(x, 0) / u.diff(x))) for u in B]
    shifts = tuple(
        Q(str(u))
        for u in (-sp.solve(p[2], y)[0], -sp.solve(p[1], y)[0], B[0].diff(x).subs(y, 0))
    )
    a, b, c = shifts
    assert min(shifts) > 0 and len(set(shifts)) == 3
    assert sp.cancel(B[0].diff(x) - y - c) == 0
    assert sp.cancel(p[0] - (y + a) * (y + b) / (y + c)) == 0
    for i, d in ((1, b), (2, a)):
        assert sp.diff(sp.cancel(p[i] / (y + d)), y) == 0
        assert B[i].diff(x, y) == 0
    coeff = [hermite(shifts, j) for j in range(2)]
    det = coeff[0][0] * coeff[1][1] - coeff[0][1] * coeff[1][0]
    assert det != 0
    return dict(
        shifts=list(map(str, shifts)),
        rows=[list(map(str, r)) for r in coeff],
        determinant=str(det),
    )


def main():
    r = prod((Q(9, 2) - j) / (j + 1) for j in range(11)) / 39
    ledger = {}
    for file in ("adjacent", "adjacent5"):
        rows = json.loads((here / (file + ".json")).read_text())["cores"]
        ledger[file] = {g: checks(c.get("pencils", c)) for g, c in rows.items()}
    return dict(moments=radial(), common=str(r), checks=ledger)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
