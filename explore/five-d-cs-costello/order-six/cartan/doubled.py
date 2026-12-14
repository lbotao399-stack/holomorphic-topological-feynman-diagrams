"""Two disjoint expanded stars on core 62."""

from pathlib import Path
from itertools import product
import json
import sympy as sp
from fiber import grounded, entries

here = Path(__file__).resolve().parent
l, k, v, r, p = sp.symbols("l k v r p")


def D(u):
    a, b, c = u
    return a * b + b * c + a * c


def delta(s):
    return sp.Matrix([D(s) / i for i in s])


def chart():
    s = sp.Matrix(sp.symbols("s1 s2 s3"))
    t = delta(s)
    assert sp.factor(t.jacobian(s).det() * sp.prod(s) ** 2 / D(s) ** 3) in (-1, 1)
    assert sp.factor(sum(t) * sp.prod(s) / D(s) ** 2) == 1
    P = v * (1 - k * v + v * v)
    Q = P.subs(v, p)
    assert (
        sp.cancel(
            (Q - P) / (v - p) ** 2
            + (P.diff(v) + Q.diff(p)) / (2 * (v - p))
            - (v - p) / 2
        )
        == 0
    )
    H, R, B = sp.symbols("H R B", positive=True)
    z = sp.sqrt(H / R) * v
    assert (
        sp.simplify((H - B * z + R * z * z) / H - (1 - B * v / sp.sqrt(H * R) + v * v))
        == 0
    )
    # Positive two-face conic and Euler control.
    a, b = sp.symbols("a b", positive=True)
    c = sp.sqrt(1 + b * b)
    primitive = b * b / (1 + b * b) * (a - b / c * sp.atan(a * c / b))
    assert (
        sp.simplify(primitive.diff(a) - a * a * b * b / (a * a + b * b + a * a * b * b))
        == 0
    )
    F = (
        (c + 1 / c) * sp.atan(c / b)
        - sp.atan(b)
        + 3 / sp.sqrt(2) * sp.atan(sp.sqrt(2) * b)
    )
    assert sp.simplify(F.diff(b) - b**3 / c**3 * sp.atan(c / b)) == 0
    J = 1 - sp.pi / 4 - F.subs(b, 1) + sp.pi
    assert sp.simplify(J - 1 - sp.pi + 3 * sp.sqrt(2) * sp.atan(sp.sqrt(2))) == 0
    assert sp.simplify(1 + (v - 1 / v) ** 2 / 4 - (v + 1 / v) ** 2 / 4) == 0
    return dict(identities=7, box=str(sp.simplify(24 * J / 5)))


def graph():
    edges = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][62]["edges"]
    edges = list(map(tuple, edges))
    tips = [2, 3, 9]
    tri = [6, 5, 1]
    net = [e for e in edges if not set(e) & {0, 7, 8}]
    pairs = [tuple(sorted((tri[i - 1], tri[i - 2]))) for i in range(3)]
    legs = [tuple(sorted((a, b))) for a, b in zip(tri, tips)]
    central = [tuple(sorted((a, 4))) for a in tips]
    assert set(net) == set(pairs + legs + central)
    count = 0
    for i, j, h in product((0, 1, 2), repeat=3):
        T = {
            e: sp.Integer(edges.index(e) + 1) * (1 + sp.Rational(d, 11))
            for g, d in zip((pairs, legs, central), (i, j, h))
            for e in g
        }
        q, b, t = (sp.Matrix([T[e] for e in g]) for g in (pairs, legs, central))
        s = sp.Matrix([sp.prod(q) / (v * sum(q)) for v in q])
        assert delta(s) == q
        merged = b + s
        x = merged / D(merged)
        g = x + t / D(t)
        arms, det = grounded(net, [T[e] for e in net], tips)
        assert entries(arms) == g / D(g)
        assert det == sum(q) * D(g) / (D(x) * D(g - x))
        scale = g[2]
        g = g / scale
        r = x / x[2]
        lam = x[2] / scale
        assert lam < min(g[n] / r[n] for n in range(3))
        y = sp.Symbol("y")
        C = sp.Matrix([g[0], y, 1])
        M = D(C + r) - D(C) - D(r)
        shape = M * M / (D(C) * D(r))
        k0 = shape.subs(y, g[1])
        assert k0 > 4
        derivative = sp.factor(shape.diff(y).subs(y, g[1]))
        assert derivative
        equation = sp.Poly(M**2 - k0 * D(C) * D(r), y)
        assert equation.degree() == 2 and equation.eval(g[1]) == 0
        if i == j == h == 0:
            out = dict(
                arms=list(map(str, entries(arms))),
                cycle=int(det),
                shape_squared=str(k0),
                derivative=str(derivative),
                conductances=list(map(str, g)),
                ray=list(map(str, r)),
                split=str(lam),
            )
        count += 1
    return dict(checks=count, base=out)


if __name__ == "__main__":
    print(json.dumps(dict(chart=chart(), graph=graph()), indent=2))
