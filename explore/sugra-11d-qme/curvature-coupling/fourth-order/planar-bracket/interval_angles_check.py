"""Separate finite quadrature of the original Gaussian angular derivative.

This compares finite Gauss-Legendre sums with the exact values in
interval_angles.log. It does not provide an error bound on the integral.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb, prod
from math import factorial as fac
from pathlib import Path

import flint
import numpy as np
from sympy import Rational, log, pi, zeta


@cache
def moment(i, j, k, l, m, n):
    v = F(comb(2 * j, j), 4**j)
    v *= F(fac(l) * 2 ** (l + 2), prod(17 + 2 * k + 2 * z for z in range(l + 2)))
    if i:
        v *= sum(F((-1) ** r * comb(8, r), (1 + m + r) * (9 + n - r)) for r in range(9))
    else:
        v *= F(fac(n) * fac(8), fac(n + 9) * (10 + m + n))
    return v


def shape(i):
    # Independent shape chart. d,e are the two coefficients of the starting current.
    d, e, u, x, r, m, n = flint.fmpz_mpoly_ctx.get(tuple("deuxrmn")).gens()
    y1, y2 = -d * (r + x * m) - e, -d * (r + x * n) - e
    j1, j2 = u * (y1 + m) - i * m, u * (y2 + n)
    k1, k2 = y1 - j1, y2 - j2
    v = (y1 * j2 - y2 * j1) * ((y1 + 1) * j2 - (y2 + 1) * (j1 + i))
    v *= (-j2 * k1 if i else -k2 * (k1 + 1)) * u * (u - i)
    ans = defaultdict(F)
    for powers, value in v.terms():
        a, b, *other = map(int, powers)
        ans[a, b] += int(value) * moment(i, *other)
    return ans


def read():
    lines = Path(__file__).with_name("interval_angles.log").read_text().splitlines()
    rows = []
    for line in lines[-3:-1]:
        a, b, c = map(Rational, line.split()[2:])
        rows.append(
            float((a + b * pi**2 + c * (pi**2 * log(2) - 7 * zeta(3) / 6)).evalf(30))
        )
    return np.array(rows)


def quadrature(n):
    # A mesh of n^5 interior nodes. No static recursions or radial integration by parts.
    nodes, weights = np.polynomial.legendre.leggauss(n)
    nodes = (1 + nodes) / 2
    weights = weights / 2
    a = nodes[:, None, None]
    d = nodes[None, :, None]
    z = nodes[None, None, :]
    WA = weights[:, None, None] * weights[None, :, None] * weights[None, None, :]
    shapes = [shape(i) for i in (0, 1)]
    result = np.zeros(2)
    E = 1 - z
    for u, wu in zip(nodes, weights):
        for vv, wv in zip(nodes, weights):
            v, w = (1 - u) * vv, (1 - u) * (1 - vv)
            b, c, l, h, f = a / u, d / v, (1 - a) / u, (1 - d) / v, 1 / w
            length = a * (1 - a) / u + d * (1 - d) / v + (a - d) ** 2
            R = z / (length * E)
            J = R * (1 - d) * (d / v + a - d) * E
            A = 1 + (b + c) * R
            root = R / np.sqrt(E * A * u * v * w)
            x = b * c + b * f + c * f
            p = b * h
            q = c * l

            def deriv(t, s, root=root, A=A):
                y = t / root
                r = (E - 1 / A) / 2
                return 2 * (r * root * np.arctan(y) + (s - r * t) / (1 + y * y))

            d1 = deriv(R * f + R * R * b * c / A, -b * c * (R / A) ** 2)
            d2 = deriv(R * l + b * R / A, b * (b + c) * (R / A) ** 2)
            d3 = deriv(R * h + c * R / A, c * (b + c) * (R / A) ** 2)
            val = (
                ((p + q) * x + 2 * p * q) * d1
                + ((q - 2 * p) * x - p * q) * d2
                + ((p - 2 * q) * x - p * q) * d3
            )
            val *= (
                -(((1 - a) * (1 - d)) ** 3)
                * (u * v) ** 3.5
                * w**4.5
                * length
                * wu
                * wv
                * WA
                * (1 - u)
                * E**9.5
                / z**2
            )
            for i, coeff in enumerate(shapes):
                polynomial = sum(float(c) * E**j * J**k for (j, k), c in coeff.items())
                result[i] += np.sum(polynomial * val) / (1 + i)
    return result * 1536**2 / (48 * np.pi)


if __name__ == "__main__":
    ref = read()
    for n in (16, 32):
        sums = quadrature(n)
        bound = 100000 if n == 16 else 1000000
        assert np.all(abs(sums - ref) * bound < abs(ref))
        print(n**5, "nodes per graph, both relative differences below 1/" + str(bound))
