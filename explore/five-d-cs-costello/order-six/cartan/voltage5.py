"""Direct verification of current simplices, volume elements and a telescoper."""

from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path

import networkx as nx
import sympy as S

here = Path(__file__).resolve().parent


def eq(a, b=0):
    z = S.cancel(a - b)
    assert z == 0, z


def chamber(k):
    edges = json.loads((here / "fractions5.json").read_text())["cores"][k]["edges"]
    index = [i for i, e in enumerate(edges) if 0 not in e and 5 not in e]
    sub = [tuple(edges[i]) for i in index]
    E = range(len(sub))
    trees = [
        set(row)
        for row in combinations(E, 5)
        if nx.is_tree(nx.Graph([sub[i] for i in row]))
        and len({j for i in row for j in sub[i]}) == 6
    ]
    T = S.symbols("T0:7")
    poly = sum(S.prod(T[i] for i in E if i not in row) for row in trees)
    h0, f, g, v1, v2, r, s = S.symbols("h f g v1 v2 r s")
    params = [v1, g, f, v2, h0] if k == 1 else [v1, g, v2, f, h0]
    at = {v1: 0, g: 0, f: 0, v2: 0, h0: 1, r: S.Rational(2, 7), s: S.Rational(1, 7)}
    orders = []
    counts = Counter()
    for order in permutations(range(1, 5)):
        path = [7, *order, 6]
        orient = [(a, b) if path.index(a) > path.index(b) else (b, a) for a, b in sub]
        G = nx.DiGraph(orient)
        if any(G.out_degree(i) == 0 or G.in_degree(i) == 0 for i in order):
            continue
        paths = sorted(tuple(p) for p in nx.all_simple_paths(G, 6, 7))
        assert len(paths) == 3
        vec = [S.Matrix([int(e in set(zip(p, p[1:]))) for e in orient]) for p in paths]
        assert all(i > 0 for i in sum(vec, S.zeros(7, 1)))
        B = S.Matrix(
            [[int(a == i) - int(b == i) for a, b in orient] for i in (1, 2, 3, 4, 6)]
        )
        for x in vec:
            assert list(B * x) == [0, 0, 0, 0, 1]
        C = S.Matrix.hstack(vec[0] - vec[2], vec[1] - vec[2])
        assert B * C == S.zeros(5, 2)
        # Laplace expansion in the last two columns, with exact signs.
        jac = 0
        for i, j in combinations(E, 2):
            keep = [x for x in E if x not in (i, j)]
            jac += (
                (-1) ** (i + j + 5 + 6)
                * B[:, keep].det()
                * C[[i, j], :].det()
                * T[i]
                * T[j]
            )
        assert S.expand(jac) in (poly, -poly)
        eq((C.T * S.diag(*T) * C).det(), poly)
        # Differentiate all seven lengths at a regular test point.
        I = vec[2] + C * S.Matrix([r, s])
        delta = B.T * S.Matrix(params)
        lengths = S.Matrix([di / ii for di, ii in zip(delta, I)])
        point = at | {params[a - 1]: S.Rational(i + 1, 5) for i, a in enumerate(order)}
        J = lengths.jacobian([*params, r, s]).subs(point)
        vals = lengths.subs(point)
        assert all(t > 0 for t in vals)
        qty = poly.subs(dict(zip(T, vals))) / S.prod(I.subs(point))
        eq(abs(J.det()), qty)
        # Original Laplacian inverted directly.
        M = (B * S.diag(*[1 / t for t in vals]) * B.T).inv()
        assert M[:, 4] == S.Matrix(params).subs(point)
        gap = "g<f" if order.index(2) < order.index(2 + k) else "f<g"
        counts[gap] += 1
        orders.append(dict(order=order, gap=gap, paths=paths, jac=str(qty)))
    assert counts == ({"g<f": 4} if k == 1 else {"g<f": 3, "f<g": 1})
    return dict(edges=index, trees=len(trees), orders=orders)


def moment():
    s, t, f, R = S.symbols("s t f R")
    Y = 1 / (1 - f * t)

    def op(H):
        return f * (1 - f) * H.diff(f) + (1 + 2 * s - (1 + s) * f) * H

    def dt(H):
        return H.diff(t) + H.diff(R) / (1 - t) + s * (1 / t - 1 / (1 - t)) * H

    eq(op(Y), 1 + 2 * s - f * dt(t * (1 - t) * Y))
    eq(op(R * Y), (1 + 2 * s) * R + Y - 1 - f * dt(t * (1 - t) * R * Y))
    Z = -S.log(1 - f) / f
    eq(op(Z).subs(s, 0), 1)
    # At s=0 the two analytic solutions have the indicated power coefficients.
    terms = [S.harmonic(n + 1) / (n + 1) for n in range(20)]
    H = sum(x * f**i for i, x in enumerate(terms))
    first = S.Poly(op(H).subs(s, 0), f)
    second = S.Poly(op(op(H)).subs(s, 0), f)
    for n in range(20):
        eq(first.nth(n), S.Rational(1, n + 1))
        eq(second.nth(n), int(n == 0))
    # The determinant of the chart used for the positive tests.
    z, y = S.symbols("z y")
    g = f * t
    w = g + (f - g) * z
    for v in [w + (f - w) * y, f + (1 - f) * y]:
        eq(
            S.Matrix([g, w, v]).jacobian([t, z, y]).det(),
            f * (f - g) * (f - w if v.has(z) else 1 - f),
        )
    return dict(identities=2, series=list(map(str, terms)), integral="2*zeta(3)")


if __name__ == "__main__":
    print(
        json.dumps(
            dict(cores={k: chamber(k) for k in (1, 2)}, control=moment()), indent=2
        )
    )
