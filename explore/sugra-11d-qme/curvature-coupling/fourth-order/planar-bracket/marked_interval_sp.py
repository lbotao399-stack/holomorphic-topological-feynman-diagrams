"""A single Moyal insertion in the two series-parallel four-cycle Wilson pairs."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb, prod
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import fmpz_mpoly_ctx as Poly

P = Path(__file__).resolve().parent
ep = run_path(str(P / "interval_sp.py"))
beta = ep["beta"]
ctx = Poly.get(("a", "u", "x", "s", "m", "n", "w"))
a, u, x, s, m, n, w = ctx.gens()


@cache
def angular(j):
    z = sp.Symbol("z")
    k = z**2
    arcsine = [1 / z]
    for ell in range(8):
        arcsine.append(
            sp.cancel((F(comb(2 * ell, ell), 4**ell) - k * arcsine[-1]) / (1 - k))
        )
    ratio = arcsine[4 + j] - 2 * arcsine[5 + j] + arcsine[6 + j]
    expr = sp.cancel(-sp.diff(ratio, z) / (2 * z))
    assert 0 <= j <= 2
    num, den = sp.fraction(expr)
    e = sp.degree(den, z)
    coeff = den.subs(z, 0)
    assert sp.expand(coeff * (1 + z) ** e - den) == 0
    p = sp.Poly(num, z)
    return int(e), tuple(F(v, coeff) for v in p.all_coeffs()[::-1])


@cache
def moment(j, k):
    e, p = angular(k)
    value = log = F()
    for ell, v in enumerate(p):
        d = 2 * j + 2 + ell
        for i in range(d + 1):
            coeff = 2 * v * comb(d, i) * (-1) ** (d - i)
            b = i - e + 1
            if b == 0:
                log += coeff
            else:
                value += coeff * (F(2) ** b - 1) / b
    return value, log


@cache
def finish(i, j, h, k):
    assert j <= i + 3
    ans = [F(), F()]
    for d in range(h + 1):
        t = 4 + i + d - j
        for ell in range(2):
            ans[ell] += F(comb(h, d) * (-1) ** d, t) * (
                moment(j, k)[ell] - moment(j + t, k)[ell]
            )
    return tuple(ans)


@cache
def rt(j, extra):
    # Integrate beta^j in t,r against r(1-r), optionally times r^2+(1-r)^2.
    def val(i):
        return beta(F(2), i + 1) if not extra else beta(F(4), i + 1) + beta(F(2), i + 3)

    return tuple(
        (
            (-1) ** ell * comb(j + 1, ell) * val(ell)
            - (val(j + 1) if ell == j + 1 else 0)
        )
        / (j + 1)
        for ell in range(j + 2)
    )


@cache
def xs(k, j):
    return beta(F(17, 2) + k, j + 1) / (j + 1)


@cache
def tail(i, j, k, d, c, b, r):
    # b=0 -> unmarked angular weight, b=2 -> v^2 when r=1 or (1-v)^2 when r=0
    y = rt(j, r)
    z = [F(), F()]
    weights = [1] if b == 0 else [0, 0, 1] if r else [1, -2, 1]
    for ell, v in enumerate(y):
        if v:
            for j0, o in enumerate(weights):
                if o:
                    for a0, x0 in enumerate(finish(i + c, ell, 5 + b, j0)):
                        z[a0] += v * o * x0
    return tuple(value * beta(F(9, 2) + c, i) * xs(k, d) for value in z)


@cache
def moment_u(m):
    return F(comb(2 * m, m), 4**m)


def integrate(shape):
    zero = ctx.constant(0)
    marks = ep["determinants"](shape, (a, zero, u, zero, x, zero, s, w, m, n, zero))
    D = marks[2:4] + marks[7:9]
    data = (m - n) ** 8 * u * (u - shape) * w * (w - 1) * prod(D)
    summands = [(data, 0, 0, 0), (data * sum(d**2 for d in D), 0, 0, 0)]
    aux = data * x * x * (m - n) ** 2
    summands.extend(
        [(aux * (w * w + (w - 1) ** 2), 2, 0, 0), (aux, 0, 2, 1), (aux, 0, 2, 0)]
    )
    ans = []
    for idx, (poly, c, b, r) in enumerate(summands):
        rows = defaultdict(F)
        for powers, coef in poly.terms():
            i, j, k, d, p, q, ell = map(int, powers)
            rows[i, ell, k, d] += (
                moment_u(j) * int(coef) / ((q + 1) * (p + 1 if shape else p + q + 2))
            )
        value = log = F()
        for key, count in rows.items():
            if count:
                v, log_coeff = tail(*key, c, b, r)
                value += v * count
                log += log_coeff * count
        assert not log, log
        v = value / (16 * (1 + shape))
        ans.append(v)
        print(
            "shape sector terms reduced integral",
            shape,
            idx,
            len(poly),
            len(rows),
            v,
            flush=True,
        )
    control = [
        F(53539651723, 31540309905910715823513600000),
        F(283691034129211, 1283933230939073139523338240000000),
    ]
    assert ans[0] == control[shape]
    print(
        "shape eta4 sigma2 and s7dV2", shape, sum(ans[1:]) / 24, 1536**2 * sum(ans[1:])
    )
    return sum(ans[1:]) / 24


def verify():
    # All nine squared areas, including the one from the projected word.
    coords = sp.symbols("a b u v x y s t m n r")
    a, b, _u, v, x, y, _s, t, m, n, r = coords
    c = 1 - a - b
    beta0 = t + y * r
    for i in (0, 1):
        areas = ep["determinants"](i, coords)
        assert len(areas) == 9
        d = areas[2:4] + areas[7:9]
        w = x * (m - n)
        assert (
            sp.expand(
                prod(areas[:2] + areas[4:7])
                - c**2
                * b**3
                * w**5
                * v**2
                * (1 - v)
                * r
                * (1 - r)
                * beta0
                * (beta0 - 1)
            )
            == 0
        )
        predicted = sum(g * g for g in d) + w * w * (
            c * c * (beta0**2 + (beta0 - 1) ** 2)
            + b * b * (v * v * (r * r + (1 - r) ** 2) + (1 - v) ** 2)
        )
        assert sp.expand(sum(g * g for g in areas) - predicted) == 0
    # Independent route in the unmarked chart.
    data = (P / "interval_sp.log").read_text().splitlines()
    assert rt(0, 0) == (F(1, 6), -F(1, 6))
    for i in (0, 1):
        (row,) = (t for t in data if t.startswith(f"{i} raw "))
        assert (
            F(row.split()[4])
            == [
                F(53539651723, 31540309905910715823513600000),
                F(283691034129211, 1283933230939073139523338240000000),
            ][i]
        )
    print("nine-area products and square sums checked for both shapes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
    for i in range(3):
        print("angular", i, angular(i)[0], *angular(i)[1])
    for i in range(10):
        assert moment(i, 0) == ep["trig"](i)
    Z = integrate(0) + integrate(1)
    print("full", Z, 24 * 1536**2 * Z)
    assert 24 * 1536**2 * Z == F(
        8609551614249634170563887, 12054462302181259613854264612236187500
    )
