"""Triangle with two free spokes behind a bridge. See bridge.md."""

import json
from fractions import Fraction as Q
import sympy as s
from resistance import shapes, density, canonical, moved, digest


def check():
    _, graph, wt = next(t for t in shapes() if t[0] == 204)
    for pair, edges, n, x, h, y, weights in density(graph, wt):
        key, perms = canonical(edges, 4, pair)
        if key != ((0, 2), (0, 3), (1, 4), (1, 4), (2, 3), (2, 5), (3, 5), (4, 5)):
            continue
        assert not weights[1] and len(perms) == 4
        a, b, c, d, e, f, g, k = n.context().gens()
        X = e + f + g
        H = (a + b) * X + e * (f + g)
        T = a * b * X + a * g * (e + f) + b * f * (e + g) + e * f * g
        Y = (c + d) * (T + k * H) + c * d * H
        F = (T + 2 * a * b * X) * (f**2 + g**2) + 2 * e * f * g * (a * f + b * g)
        p = 96 * e * F * (c + d) ** 2
        for u in perms:
            assert [moved(v, u) for v in (x, h, y)] == [X, H, Y]
        coeff = 2359296 * weights[0] / len(perms)
        assert coeff.denominator == 1
        assert coeff.numerator * sum(moved(n, u) for u in perms) == Y**2 * p
        return digest(p)
    raise ValueError("missing bridge")


def integral():
    a, b, e, f, g, x, y, u, v, w, r, z, t, L = s.symbols("a b e f g x y u v w r z t L")
    X = e + f + g
    H = (a + b) * X + e * (f + g)
    T = a * b * X + a * g * (e + f) + b * f * (e + g) + e * f * g
    F = (T + 2 * a * b * X) * (f**2 + g**2) + 2 * e * f * g * (a * f + b * g)

    def identity(p, q):
        assert s.cancel(p - q) == 0

    P = {a: f * (g * x - e) / X, b: g * (f * y - e) / X}
    identity(H.subs(P), f * g * (x + y))
    identity(T.subs(P) * X, f**2 * g**2 * (x * y + x + y))
    W = 3 * x * y + x + y
    identity(
        (X * F).subs(P),
        f * g * (f * g * (f**2 + g**2) * W - 2 * e * (f**3 * y + g**3 * x)),
    )
    identity(
        (
            (f * g * (f**2 + g**2) * W - 2 * (f**3 * y + g**3 * x))
            / (f**3 * g**3 * X**2)
        ).subs({f: 1 / u, g: 1 / v, e: 1})
        / (u * v) ** 2,
        (u**2 * (W - 2 * u * x) + v**2 * (W - 2 * v * y)) / (u + v + u * v) ** 2,
    )
    identity(s.diff(v / (u * (u + v + u * v)), v), 1 / (u + v + u * v) ** 2)
    J = (
        2
        * x
        * u
        * (W - 2 * u * x)
        / ((u + x + u * x) * (x + y) ** 2 * (x * y + x + y) ** 2)
    )
    K = (J.subs({u: x * w * z, y: x * w}) * x**2 * w).subs(x, r / w - 1) / w
    identity(
        K,
        2
        * w
        * z
        * (1 + 3 * r - 2 * w - 2 * z * (r - w))
        / ((1 + r) ** 2 * (1 + w) ** 2 * (1 + r * z)),
    )
    A1 = L - r / (1 + r)
    A2 = r - 2 * L + r / (1 + r)
    B1 = (r - L) / r**2
    B2 = (r**2 / 2 - r + L) / r**3
    for i, moment in enumerate((A1, A2, r**2 * B1, r**3 * B2)):
        power = i % 2 + 1
        expr = moment.subs(L, s.log(1 + r))
        assert expr.subs(r, 0) == 0
        identity(s.diff(expr, r), r**power / (1 + r) ** (2 - i // 2))
    combined = 2 * ((A1 * (1 + 3 * r) - 2 * A2) * B1 + 2 * (A2 - r * A1) * B2)
    boundary = 8 * t * L / (1 - t) + t * (2 - 6 * t) * L**2 / (1 - t) ** 2
    identity(
        combined.subs(r, (1 - t) / t),
        2 - 2 * L**2 / (1 - t) + s.diff(boundary, t) - s.diff(boundary, L) / t,
    )
    assert [
        s.limit(boundary.subs(L, -s.log(t)), t, a, dir=d)
        for a, d in ((0, "+"), (1, "-"))
    ] == [0, 4]
    multiplier = Q(96, 2359296) * Q(2, 5) * Q(4, 3)
    assert multiplier == Q(1, 46080)
    return dict(pi2_b=[str(multiplier * v) for v in (6, -4)], d=0)


if __name__ == "__main__":
    print(json.dumps(dict(numerator=check(), **integral()), indent=2))
