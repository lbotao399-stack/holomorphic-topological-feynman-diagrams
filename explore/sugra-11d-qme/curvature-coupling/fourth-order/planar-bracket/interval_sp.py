"""Two series-parallel two-probe Wilson integrals, including graph divisors."""

from fractions import Fraction as F
from functools import cache
from math import comb, prod
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import fmpq_mpoly_ctx

four = run_path(str(Path(__file__).resolve().with_name("interval_four.py")))
pair, geom, area = (four[k] for k in ("pair", "geom", "area"))

ctx = fmpq_mpoly_ctx.get(("a", "u", "x", "s", "m", "n", "t", "y", "r"))
a, u, x, s, m, n, t, y, r = ctx.gens()


def data(i, at):
    a, b, u, v, x, y, s, t, m, n, r = at
    edges = [(0, 1), (2, 3), (0, 4), (5, 3), (0, 3), (4, 5)]
    edges += [(1, 6), (6, 2), (1, 7), (7, 2)] if i else [(1, 2), (1, 6), (6, 7), (7, 2)]
    edges = tuple(tuple((j + 2) % 8 for j in edge) for edge in edges)
    probes = (6, 7)
    times = [
        (1 - x - s) / a,
        s / a,
        (1 - y - t) / b,
        t / b,
        1 / (1 - a - b),
        y / (b * v),
    ]
    h = x / (a * u)
    j = x / (a * (1 - u))
    times += (
        [h * (1 - m), h * m, j * (1 - n), j * n]
        if i
        else [h, j * (1 - m), j * (m - n), j * n]
    )
    times += [(1 - r) * y / (b * (1 - v)), r * y / (b * (1 - v))]
    return edges, probes, times


def determinants(i, at):
    a, b, u, v, x, y, s, t, m, n, r = at
    p = (1, 0)
    q = (0, 1)
    H = (1, 1)
    P = (m, n)

    def add(A, B):
        return tuple(a + b for a, b in zip(A, B))

    def mul(c, A):
        return tuple(c * a for a in A)

    A = add(mul(x, P), mul(s, H))
    B = mul(-t - y * r, H)
    Z = add(A, B)
    f = add(mul(a, Z), mul(-1, A))
    g = add(mul(b, Z), mul(-1, B))
    J = add(mul(u, add(f, P)), mul(-i * m, p))
    K = mul(v, add(g, mul(-r, H)))
    M = add(f, mul(-1, J))
    marks = [
        area(f, g),
        area(add(f, H), add(g, mul(-1, H))),
        area(f, J),
        area(add(f, H), add(J, mul(i, p))),
        area(g, K),
        area(add(g, mul(-1, H)), K),
        area(add(g, mul(-1, K)), mul(-1, H)),
    ]
    marks += [area(J, p), area(M, q)] if i else [area(M, p), area(add(M, p), q)]
    return marks


def verify(i, at):
    a, b, u, v, x, y, _s, _t, m, n, _r = at
    c = 1 - a - b
    w = v + (1 - b) * y * (1 - v)
    edges, probes, times = data(i, at)
    T = sp.symbols("z:11")
    tab = sp.Matrix(data(i, T)[2])
    jac = abs(
        F(tab.row_join(tab.jacobian(T)).subs(dict(zip(T, at))).det(method="domain-ge"))
    )
    import math

    d = math.lcm(*(h.denominator for h in times))
    ts = [int(h * d) for h in times]
    D, P, U, S = pair(edges, probes, ts)
    assert not P
    sigma, Z, _C0, _K, _V, _g, _cov, S, U, Y = geom(edges, probes, ts)
    Z = Z * area(*Y.tolist()[-2:])

    def fr(z):
        return F(int(z.numerator), int(z.denominator))

    U, S, sigma, Z = map(fr, (U, S, sigma, Z))
    assert U / d**4 == x * y / (a * a * b * b * c * u * (1 - u) * v * (1 - v))
    assert S * d / U == b * (1 - v) * w / y
    exact = sigma * Z * D / (ts[0] * U**8 * S**2 * U**3) * jac * d**12
    jacI = a * b * c * c * x * x * y * y * v * v * u * (u - i) * (m - n) ** 3 / w**4
    rawmarks = prod(determinants(i, at))
    assert rawmarks in [Z, -Z]
    expected = rawmarks * jacI * (S * d / U) ** 2
    print(
        "test", i, "orientation", exact / expected * F(d * d, U), "flag", Z / rawmarks
    )
    ratio = exact / expected * F(d * d, U)
    assert abs(ratio) == 1
    return ratio


@cache
def beta(z, j):
    out = F(1, z)
    for k in range(1, j + 1):
        out *= F(k, z + k)
    return out


@cache
def trig(j):
    """The moment of kappa**(j+1/2) against the divided v integral, in 1, log 2."""
    out = [F(), F()]
    for s, p in enumerate([3, 21, 49, 7]):
        exp = 2 * j + 2 + s
        for i in range(exp + 1):
            coef = F(p * comb(exp, i) * (-1) ** (exp - i), 128)
            if i == 6:
                out[1] += coef
            else:
                out[0] += coef * (F(2) ** (i - 6) - 1) / (i - 6)
    return tuple(out)


@cache
def done(i, j):
    """Put kappa=(1-b)y and integrate 1-b from kappa to 1."""
    assert j <= i + 3
    out = [F(), F()]
    for h in range(6):
        d = i + 4 + h - j
        for k in range(2):
            out[k] += F((-1) ** h * comb(5, h), d) * (trig(j)[k] - trig(j + d)[k])
    return tuple(out)


@cache
def coefficient(shape, indices):
    i, j, k, s, m, n, t, _h, r = indices
    coef = (
        beta(F(9, 2), i) * F(comb(2 * j, j), 4**j) * beta(F(17, 2) + k, s + 1) / (s + 1)
    )
    coef /= (n + 1) * (m + 1 if shape else m + n + 2)
    coef /= (r + 1) * (t + 1)  # r(1-r) is included in the polynomial.
    return coef


def integrate(shape):
    """The four remaining determinants at the first fork carry no v."""
    z = ctx.constant(0)
    marks = determinants(shape, (a, z, u, z, x, y, s, t, m, n, r))
    beta0 = t + y * r
    polys = [
        (m - n) ** 8,
        u * (u - shape),
        r * (1 - r),
        beta0 * (beta0 - 1),
        *marks[2:4],
        *marks[7:9],
    ]
    data = prod(sorted(polys, key=len))
    print("terms", shape, len(data), flush=True)
    from collections import defaultdict

    rows = defaultdict(F)
    for powers, coef in data.terms():
        indices = tuple(map(int, powers))
        i, j, _k, _ll, _mm, _nn, tt, yy, _rr = indices
        C = F(int(coef.numerator), int(coef.denominator)) * coefficient(shape, indices)
        for h in range(tt + 2):
            rows[i, yy + h] += C * (-1) ** h * comb(tt + 1, h)
    ans = [F(), F()]
    for (i, j), c0 in rows.items():
        if not c0:
            continue
        for h, b0 in enumerate(done(i, j)):
            ans[h] += c0 * b0
    assert ans[1] == 0, ans
    output = ans[0] / 16 / (1 + shape)
    print(shape, "raw", ans[0], "eta^4", output, "s6V2", 1536**2 * output, flush=True)
    return output


def verify_angle():
    t = sp.Symbol("tau", positive=True)
    k = t**2
    terms = [1 / t]
    for j in range(6):
        terms.append(sp.cancel((F(comb(2 * j, j), 4**j) - k * terms[-1]) / (1 - k)))
    value = -sp.diff(terms[4] - 2 * terms[5] + terms[6], t) / (2 * t)
    assert (
        sp.cancel(value - (7 * t**3 + 49 * t**2 + 21 * t + 3) / (256 * (1 + t) ** 7))
        == 0
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify_angle()
    for i in [0, 1]:
        for at in [
            [
                (1, 4),
                (1, 5),
                (1, 3),
                (2, 5),
                (2, 7),
                (3, 8),
                (1, 9),
                (1, 11),
                (3, 4),
                (1, 4),
                (4, 5),
            ],
            [
                (2, 5),
                (1, 4),
                (2, 7),
                (1, 4),
                (1, 6),
                (2, 7),
                (3, 8),
                (1, 3),
                (5, 6),
                (1, 3),
                (2, 9),
            ],
        ]:
            assert verify(i, tuple(F(a, b) for a, b in at)) == 1
    val = sum(integrate(i) for i in range(2))
    print("sum eta^4", val, "s6V2", val * 1536**2)
    assert val == F(1392224658064841, 725701391400345687556669440000000)
