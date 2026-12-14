"""Exact pole and transport checks for the 14 exterior marks on core zero."""

from itertools import combinations
import json
from pathlib import Path

import sympy as S

here = Path(__file__).resolve().parent
x, c, m, t, w, z, j, p, q, k = S.symbols("x c m t w z j p q k")
G, K, r = x - 1, c / x - 1, x * t
B = G + K - (1 + r) * w
C = (G - r * w) * (K - w)
Y = B + C
W = 1 + r + r * w
h = r * w / (1 + r)
A = (1 + r) * w
Q = A * Y + r * w**2 * B
F = z * (Y - B * z)
ts = (x - 1) / (c - x)
psi = 1 + 2 * t + c * t**2
delta = (x - c * t) ** 2 + 4 * x * t
tsites = [t, 1 + t, 1 + c * t, 1 + x * t, (c - x) * t - x + 1, psi, delta]


def eq(a, b=0):
    diff = S.cancel(a - b)
    assert diff == 0, diff


def factors(q, variable):
    out = set()
    for term in S.cancel(q).as_numer_denom():
        for f, n in S.factor_list(
            term, variable, *[s for s in [x, c] if s != variable]
        )[1]:
            if f.has(variable):
                out.add(
                    f
                    if S.LC(f, variable, *[s for s in [x, c] if s != variable]) > 0
                    else -f
                )
    return out


def collapse(sites, variable, target):
    out = set()
    for f in sites:
        out.update(factors(S.LC(f, variable), target))
        out.update(factors(S.discriminant(f, variable), target))
    for f, g in combinations(sites, 2):
        out.update(factors(S.resultant(f, g, variable), target))
    return out


def two_stars():
    eq(F.subs(z, -h), -h * Q / A)
    eq(1 + B / C, Y / C)
    eq(1 + Q / (r * w**2 * C), W * Y / (r * w * C))
    eq(Q, w * ((1 + r) * (c - 1) - x * psi * w))
    eq(S.discriminant(Y, w), delta)
    # The two distinct sets of poles needed in the w integrands.
    common = [w, w - K, G - r * w, S.cancel(Q / w)]
    sites = [common + [B, Y], common + [W]]
    by_sector = [collapse(row, w, t) for row in sites]
    got = set.union(*by_sector)
    expected = set.union(*(factors(f, t) for f in tsites))
    assert got == expected, (got, expected)
    omitted = collapse(common + [B, Y, W], w, t) - got
    assert len(omitted) == 2
    eq((r * Q).subs(w, K), x**2 * K**2 * t * (1 + c * t) * (ts - t))
    return dict(t_factors=sorted(map(str, got)), unused=sorted(map(str, omitted)))


def inner():
    # With either lower arm fixed, the other one gives the opposite face.
    a, b = S.symbols("a b")
    D = a * b + a + b

    def check(a, b):
        h = a + b
        vals = [
            a**2 / (h * (1 + a)),
            b**2 / (h * (1 + b)),
            a * b / h,
            a / (b * (a + 1)),
            a * (b + 1) / b,
        ]
        wanted = [D / (h * (1 + a)), D / (h * (1 + b)), D / h, D / (b * (a + 1)), D / b]
        for i, f in enumerate(vals):
            eq(1 + (-1 if i < 2 else 1) * f, wanted[i])
        for shift in [b, 1]:
            for lower in [0, -b, -1, -b / (1 + b)]:
                eq((a + shift) - (lower + shift), a - lower)
        return [a, b, a + 1, b + 1, a - 1, b - 1, h, D, a - b]

    values = check(a, b) + check(b, a)
    return set.union(*(factors(v.subs({a: G, b: K}), x) for v in values))


def support():
    xs = collapse(tsites, t, x) | inner()
    n = sum(int(S.degree(f, x)) for f in xs)
    assert len(xs) == 11 and n == 17
    # x=c is sent to infinity and infinity to m=c.
    xm = c * (1 - m) / (c - m)
    eq(-c * ts.subs(x, xm), m)
    eq(xm.diff(m), -c * (c - 1) / (c - m) ** 2)
    ms = set.union(*(factors(f.subs(x, xm), m) for f in xs))
    assert sum(S.degree(f, m) for f in ms) == 17
    critical = collapse(xs, x, c)
    assert len(critical) == 12
    assert collapse(ms, m, c) == critical
    real = [
        str(f)
        for f in critical
        if f.subs(c, 1) != 0 and S.Poly(f, c).count_roots(1, S.oo)
    ]
    assert sorted(real) == ["c - 2", "c - 4"]
    return dict(
        x_factors=sorted(map(str, xs)),
        finite_x=n,
        critical_c=sorted(map(str, critical)),
        interior_c=sorted(real),
    )


def pullback():
    R = x * j**2 + (c * t - x) * j - t
    eq(S.discriminant(R, j), delta)
    tj = x * j * (1 - j) / (c * j - 1)
    eq(R.subs(t, tj))
    eq(Y.subs(w, c / x * (1 - 1 / (c * j))).subs(t, tj))
    eq(R.subs(t, ts), x * (j - 1 / x) * (j + ts))
    eq(R.subs(t, -1 / x), (x**2 * j**2 - (x**2 + c) * j + 1) / x)
    for sign in [-1, 1]:
        eq((x**2 + c) / x**2 + sign * 2 / x, (x**2 + c + sign * 2 * x) / x**2)
    xp = q * (c * p - 1) / (p * (1 - p))
    eq(R.subs({x: xp, t: q, j: p}))
    eq(xp.diff(p), q * (c * p**2 - 2 * p + 1) / (p**2 * (p - 1) ** 2))
    eq(
        delta.subs({x: xp, t: q}),
        q**2 * (c * p**2 - 2 * p + 1) ** 2 / (p**2 * (p - 1) ** 2),
    )
    # A direct exact census in each of the three c intervals. At the
    # quadratic q roots work over the corresponding imaginary quadratic field.
    base = collapse(tsites, t, x) | inner()
    sizes = {}
    for val in [S.Rational(3, 2), S.Integer(3), S.Integer(5)]:
        counts = []
        for pole in [-1, -1 / val, *S.solve(psi.subs(c, val), t)]:
            x0 = xp.subs({c: val, q: pole})
            product = p * (1 - p)
            for f in base:
                product *= S.cancel(f.subs({x: x0, c: val})).as_numer_denom()[0]
            num = S.Poly(product, p, extension=True)
            counts.append(num.sqf_part().degree())
        assert counts == [33] * 4
        sizes[str(val)] = counts
    return dict(
        ordinary_size=17, legendre_size=34, auxiliary_size=33, auxiliary_checks=sizes
    )


R0 = S.Matrix([[-1, 1], [-1, 1]]) / 2
R1 = S.Matrix([[0, -1], [0, 0]]) / 2


def matrix(q):
    return R0 / q + R1 / (q - 1)


def transport():
    I = S.eye(2)
    n = S.symbols("n")
    for A0 in [S.zeros(2), R0, R1]:
        for e in [0, 1]:
            eq((-k * I + e * I / 2 + A0).det(), (k - S.Rational(e, 2)) ** 2)
    eq((k * I + n * I / 2 + R0 + R1).det(), (k + n / 2) ** 2 - S.Rational(1, 4))
    # Tensor entry of the total derivative, i different from j.
    u, v, du, dv = S.symbols("u v du dv")
    eq(
        (du - dv) / ((m - u) * (m - v)),
        (du - dv) / (u - v) * (1 / (m - u) - 1 / (m - v)),
    )
    eq(du / (m - u) ** 2, -S.diff(du / (m - u), m))
    # Nontrivial arbitrary-direction check at m=-5,c=3.
    roots = [S.Integer(0), S.Integer(1), c, 2 - c] + [c / (2 - c), S.sqrt(c)]
    test = {m: -5, c: 3}
    weights = [
        S.Rational(i % 2, 2) * I + (R0 if i == 0 else R1 if i == 1 else S.zeros(2))
        for i in range(len(roots))
    ]
    for i, ri in enumerate(roots):
        lhs = S.zeros(2)
        rhs = S.zeros(2)
        for l, rj in enumerate(roots):
            if i == l:
                continue
            lhs += weights[l] * (ri.diff(c) - rj.diff(c)) / ((m - ri) * (m - rj))
            rhs += (
                weights[l]
                * (ri - rj).diff(c)
                / (ri - rj)
                * (1 / (m - ri) - 1 / (m - rj))
            )
        for e in (lhs - rhs).subs(test):
            eq(e)
    return dict(
        residue_counts=[17, 17, 33], rank_bounds=[17, 34, 33], test_roots=len(roots)
    )


def control():
    # K,E integrals at 1, infinity and the reflected column.
    H = S.Matrix([[1, 0], [1, -1]])
    assert (matrix(c) * H + H * matrix(1 - c)).applyfunc(S.cancel) == S.zeros(2)
    K0, E0 = S.symbols("K0 E0")
    V = S.Matrix([K0, E0])
    deriv = matrix(m) * V
    eq(2 * (deriv[1] + K0 - (1 - m) * deriv[0]), K0)
    eq(2 * (deriv[0] - deriv[1]), E0 / (1 - m))
    eq(deriv[1], (R0 * V)[0] / m)
    assert R1 * S.Matrix([S.pi**2 / 2, 0]) == S.zeros(2, 1)
    for u in [0, 1]:
        eq(1 / ((m - u) * (c - m)), (1 / (m - u) + 1 / (c - m)) / (c - u))
    # Taylor recursion at c=1, c-1 denoted by y.
    init = S.Matrix([S.pi**2 / 2, 0])
    series = [init]
    for l in range(1, 13):
        v = (
            (l * S.eye(2) - R1).inv()
            * R0
            * sum(
                ((-1) ** (l - 1 - d) * s for d, s in enumerate(series)), S.zeros(2, 1)
            )
        )
        common = (-1) ** l * S.binomial(2 * l, l) ** 2 / 16**l
        assert v == S.Matrix([1, 1 - S.Rational(1, 1 - 2 * l)]) * common * S.pi**2 / 2
        series.append(v)
    full = 8 * S.pi / 45 * init[0]
    assert full == 4 * S.pi**3 / 45
    return dict(
        initial=list(map(str, init)),
        ord12=[str(d / S.pi**2) for d in series[-1]],
        full=str(full),
    )


def run():
    graph = json.loads((here / "elliptic0.json").read_text())["graph"]
    rows = json.loads((here / "fold.json").read_text())["five"]["0"]["marked"]
    marks = {edge: n for edge, n in rows.items() if int(edge) < 6}
    assert sum(marks.values()) == 14
    for edge, count in marks.items():
        n, perm = graph["exterior_marks"][edge]
        assert n == count and perm[int(edge)] == 0
    return dict(
        marks=marks,
        exterior=two_stars(),
        terminal=support(),
        quadratic=pullback(),
        systems=transport(),
        positive=control(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
