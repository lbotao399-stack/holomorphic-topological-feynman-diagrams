"""The split response domain, its two angles and the fixed cubic."""

import json
from itertools import product
import sympy as sp
from ninth import here, pencil, parameterization, r, t, y, z


def chart(E, row, i):
    pair, free, data = parameterization(E, row)
    perm = [free[j] for j in (i, i + 1)] + [
        q for j, q in enumerate(free) if j not in (i, i + 1)
    ]
    s1, s2, s3, s4 = [E.index(q) for q in perm]
    a, g, b, d, f, h, A, B, arms = pencil(data, pair + perm[:2])
    c = a + f
    assert b == d == 0 and B == sp.expand(z * B.diff(z))
    U = row["neighbours"]
    m = row["chosen"][1]
    n = sum(pair[1]) - m
    assert n in U
    assert sp.expand(arms[U.index(n)] + c * z) == 0
    last = next(q for q in U if q not in (m, n))
    D = arms[U.index(last)]
    w = D.diff(z)
    assert sp.expand(g * D - w * A - c * (f - g * y)) == 0
    assert sp.expand(D.diff(y) - w + c) == 0
    point = {r: s1 + 1, t: s2 + 1}

    def ev(q):
        return sp.cancel(q.subs(point))

    for q in (g, f, -c, w, w - c, -a):
        assert ev(q) > 0
    for q in (f, c, w, w - c, -a):
        assert ev(q.diff(r)) != 0

    def root(q):
        return -q.subs(r, 0) / q.diff(r)

    lo, mid, high = [root(q) for q in (f, c, w)]
    shape = sp.factor((mid - lo) / (high - lo))
    derivative = ev(shape.diff(t))
    assert derivative and ev(shape) not in (0, 1)
    assert max(sp.degree(x, t) for x in sp.fraction(shape)) <= 3
    # Cubic after sending the roots to zero, the fixed parameter and one.
    x = sp.symbols("x")
    F = sp.cancel(-c * f / w)
    rate = -c.diff(r) * f.diff(r) * (high - lo) / w.diff(r)
    assert (
        sp.cancel(F.subs(r, lo + x * (high - lo)) * (x - 1) - rate * x * (x - shape))
        == 0
    )
    return dict(
        edges=[s1, s2, s3, s4],
        positive=list(map(str, map(ev, [g, f, -c, w]))),
        shape=str(shape),
        value=str(ev(shape)),
        derivative=str(derivative),
    )


def transport():
    u, p, up, pp, h, hp = sp.symbols("u p up pp h hp")
    lam = (pp - up) / (p - u)
    X = up + lam * (r - u)
    # h(r-u) is the affine radicand of the angle multiplier.
    assert (
        sp.cancel(
            (hp / h + lam) / 2
            - (hp / h + (X - up) / (r - u)) / 2
            - (X - pp) / (r - p)
            + X.diff(r)
        )
        == 0
    )
    x, q = sp.symbols("x q")
    M = x**3 + u * x**2 + p * x
    R = M.subs(x, q)
    # d_q of the normalized differential minus the exact derivative.
    assert (
        sp.cancel(
            (R - M) / (x - q) ** 2
            + (R.diff(q) + M.diff(x)) / (2 * (x - q))
            - (x - q) / 2
        )
        == 0
    )
    return 2


def control():
    k, w, f, g = sp.symbols("k w f g", positive=True)
    F = g * f / w
    P = 2 / sp.sqrt(g) * sp.atan(k / sp.sqrt(g))
    Q = 2 / sp.sqrt(g + f) * sp.atan(k / sp.sqrt(g + f))
    R = 2 / sp.sqrt(w + g) * sp.atan(k * sp.sqrt(w + g) / g)
    assert (
        sp.simplify(P.diff(k) - Q.diff(k) - 2 * (1 / (k * k + g) - 1 / (k * k + g + f)))
        == 0
    )
    assert (
        sp.simplify(
            P.diff(k)
            - R.diff(k)
            - 2 * (1 / (k * k + g) - 1 / (k * k + g + w * k * k / g))
        )
        == 0
    )
    answer = (
        sp.pi / sp.sqrt(g)
        - 2 / sp.sqrt(g + f) * sp.atan(sp.sqrt((g + f) / F))
        - R.subs(k, sp.sqrt(F))
    )
    unit = answer.subs({g: 1, w: 1, f: 1})
    assert sp.simplify(unit - sp.pi + 2 * sp.sqrt(2) * sp.atan(sp.sqrt(2))) == 0
    return str(unit)


if __name__ == "__main__":
    rows = json.loads((here / "fiber.json").read_text())["cores"]
    census = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    out = {
        k: chart(list(map(tuple, census[int(k)]["edges"])), row, int(k in ("56", "59")))
        for k, row in rows.items()
        if row["box"]["split"]
    }
    print(
        json.dumps(dict(charts=out, transport=transport(), control=control()), indent=2)
    )
