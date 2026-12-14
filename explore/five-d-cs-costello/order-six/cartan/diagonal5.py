"""Two terminal translations and complete period transport on marked cores 1 and 2."""

from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import sympy as s
import seven5

here = Path(__file__).resolve().parent
u, l, w, g, f, h, z = s.symbols("u l w g f h z")
H = s.Matrix([[u, w, g], [w, l, f], [g, f, h]])
J = H.adjugate()
D = H.det()
a, b, e, G, c, d = (
    -J[0, 1],
    -J[0, 2],
    sum(J[0, :]),
    -J[1, 2],
    sum(J[1, :]),
    sum(J[2, :]),
)
tests = Counter()


def check(group, expr):
    value = s.factor(s.cancel(expr))
    assert value == 0, value
    tests[group] += 1


def identities():
    check("response", a * d - b * c - (w - g) * D)
    check("response", b * c - e * G - (g - f) * D)
    check("response", a * d - e * G - (w - f) * D)
    check("response", G * (a + b) + b * (a + c) - g * D)
    check("response", G * (a + b) * c + e * G * (a + c) - (h - f) * G * D)
    check("response", G * (c + d) + c * (b + d) - (u - w) * D)
    check("response", G * (c + d) * b + e * G * (b + d) - (l - w + g - f) * G * D)
    # Four-edge face. y runs and x=0, then interchange the outer terminals.
    for r, A1, A2 in [(u, g, f), (l, f, g)]:
        X = r - w
        Y = z
        A = X + Y
        U = w * A + X * Y
        W = A2 * X + A1 * Y
        R = h * A - (A1 - A2) ** 2
        arms = [U - W, R - W, W]
        sep = [R, U, U + R - 2 * W]
        P = [
            X * (X - A1 + A2) / (r - A1),
            (A2 - A1) * (X - A1 + A2) / (h - A1),
            (A1 - A2) * X / A1,
        ]
        for arm, p in zip(arms, P):
            check("face", X - arm.subs(z, 0) / arm.diff(z) - p)
        for S, coeff in zip(sep, (h, r, r + h - 2 * A1)):
            check("face", S.diff(z) - coeff)
        C = s.cancel((U * R - W * W) / A)
        check("face", C.subs(z, (l if r == u else u) - w) - D)


def square_class(x):
    n = 0
    for poly in s.fraction(s.cancel(x)):
        assert poly != 0
        n += sum(s.degree(term, u) for term, m in s.factor_list(poly, u)[1] if m % 2)
    return int(n + n % 2)


def tags(k, point):
    s0 = point.copy()
    del s0[u]
    prim = {}
    if k == 1:
        r = s.cancel(e * G / (b * c)).subs(point)
        eq = (e * G - r * b * c).subs({i: j for i, j in s0.items() if i != l})
        s0[l] = -eq.subs(l, 0) / eq.diff(l)
        check("chart", s0[l].subs(u, point[u]) - point[l])
        assert s0[l].diff(u).subs(u, point[u]) != 0
        for name, p in [
            ("F", G * (a + b) / (b * (a + c))),
            ("S", G * (c + d) / (c * (b + d))),
        ]:
            p = s.factor(p.subs(s0))
            assert all(s.degree(t, u) <= 1 for t in s.fraction(p))
            prim[name] = p * (p + 1) * (p + r)
        prim["complete"] = s.S.One
    else:
        for mark, j in [(3, d), (4, c)]:
            for name, v in [("zero", 0), ("G", G), ("pole", -c * d / (c + d))]:
                val = (j / e) * (a * b + (a + b) * (G - v))
                prim[str(mark) + "_" + name] = s.factor(val.subs(s0))
    states = [1, u + l - 2 * w, D]
    for t, F, M in ((u, g, f), (l, f, g)):
        states.extend(
            [
                (t - w) * (t - w - F + M) / (t - F),
                t - w - F + M,
                t - w,
                t,
                t + h - 2 * F,
            ]
        )
    states = [s.factor((D * v).subs(s0)) for v in states]
    counts = {key: [square_class(val * y) for y in states] for key, val in prim.items()}
    assert max(max(v) for v in counts.values()) <= 8
    return counts


def graph(k):
    E = json.loads((here / "fractions5.json").read_text())["cores"][k]["edges"]
    marks = json.loads((here / "adjacent5.json").read_text())["cores"][str(k)]["marked"]
    graph = nx.Graph(E)
    perms = sorted(
        tuple(E.index(sorted((p[i], p[j]))) for i, j in E)
        for p in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter()
    )
    cotrees = {
        tuple(i for i in range(12) if i not in tree)
        for tree in combinations(range(12), 7)
        if nx.is_tree(nx.Graph([E[i] for i in tree]))
    }
    assert len(cotrees) == (384 if k == 1 else 392)
    for p in perms:
        assert {tuple(sorted(p[i] for i in cut)) for cut in cotrees} == cotrees
    assignments = {}
    counts = Counter()
    for j, n in marks.items():
        p = next(p for p in perms if p[int(j)] in ((3,) if k == 1 else (3, 4)))
        assignments[j] = [n, p[int(j)], p]
        counts[p[int(j)]] += n
    assert sum(counts.values()) == (17 if k == 1 else 45)
    test = seven5.first() if k == 1 else seven5.second()
    params = dict(zip(test["parameters"], test["values"]))
    exterior = {i: v.subs(params) for i, v in test["T"].items()}
    p, q = 2, 2 + k
    lap = seven5.laplacian(E, exterior)
    keep = [p, q, 6, 1, 4 if k == 1 else 3]
    M = lap.extract(keep, keep).inv()[:3, :3]
    scale = M[2, 2]
    exterior = {i: v / scale for i, v in exterior.items()}
    M = M / scale
    point = {u: M[0, 0], w: M[0, 1], l: M[1, 1], g: M[0, 2], f: M[1, 2], h: s.S.One}
    val = (a, b, e, G, c, d)
    for x, y in zip(val, test["conductances"]):
        check("chart", (x / D).subs(point) - scale * y.subs(params))
    V = test["V"].subs(params) / scale**5
    for i1, i2, i3, x, y in product([1, 2], repeat=5):
        t = exterior | {0: i1, 1: i2, 2: i3, 7: x, 9 + k: y}
        U = sum(s.prod(t[i] for i in cut) for cut in cotrees)
        u1, l1, w1, g1, f1, h1 = (point[r] for r in (u, l, w, g, f, h))
        X = x + u1 - w1
        Y = y + l1 - w1
        A = X + Y
        B = w1 * A + X * Y
        W = f1 * X + g1 * Y
        R = h1 * A - (g1 - f1) ** 2
        C = (B * R - W**2) / A
        expected = (
            V
            / M.det()
            * (
                C
                + R * i1
                + B * i2
                + (B + R - 2 * W) * i3
                + A * (i1 * i2 + i1 * i3 + i2 * i3)
            )
        )
        check("cotree", U - expected)
    return dict(
        automorphisms=len(perms),
        cotrees=len(cotrees),
        mark_maps=assignments,
        counts=counts,
        point={str(i): str(j) for i, j in point.items()},
        branch_counts=tags(k, point),
    )


def periods():
    # Odd-degree curves of genus 1,2,3. Root motion and traceless matrix.
    out = {}
    for n in (3, 5, 7):
        roots = [s.Integer(i**2 + 1) for i in range(1, n + 1)]
        P = s.prod(z - t for t in roots)
        for t in roots:
            p = s.cancel(P / (z - t))
            b = p.subs(z, t)
            R = s.cancel((p.diff(z) - (p - b) / (z - t)) / (2 * b))
            matrix = []
            for k in range(n - 1):
                T = s.cancel((z**k - t**k) / (2 * (z - t)) + t**k * R)
                W = -(t**k) / ((z - t) * b)
                check(
                    "period",
                    z**k / (2 * (z - t)) - T - (W.diff(z) * P + W * P.diff(z) / 2),
                )
                matrix.append([T.expand().coeff(z, i) for i in range(n - 1)])
            check("period", s.trace(s.Matrix(matrix)))
        arcs = s.zeros(n - 1)
        for i in range(n - 2):
            arcs[i, i + 1] = 1
            arcs[i + 1, i] = -1
        out[n] = int(arcs.det())
        assert out[n] == 1
    return out


def control():
    u0 = s.solve(c, u)[0].subs(h, 1)
    u1 = s.solve(G, u)[0]
    l0 = s.solve(e, l)[0].subs(h, 1)
    l1 = s.solve(b, l)[0]
    check("control", u0 - u1 - (f - g) * (w - f * g) / (f * (1 - f)))
    check("control", l1 - l0 - (f - g) * (w - f * g) / (g * (1 - g)))
    check("control", d - (u - g) * (l - f) + (w - g) * (w - f))
    check("control", (u0 - g) * (l0 - f) - (w - g) * (w - f))
    for i, j in [
        (a, w - f * g),
        (b, g * (l - l1)),
        (c, (1 - f) * (u - u0)),
        (e, (1 - g) * (l - l0)),
        (G, f * (u - u1)),
    ]:
        check("control", i.subs(h, 1) - j)
    r, t = s.symbols("r t", positive=True)
    L = r + t * (1 - z)
    check("control", s.diff(z / s.sqrt(L), z) * L ** s.Rational(3, 2) - L - t * z / 2)

    def beta(p, q):
        return s.simplify(
            s.gamma(s.Rational(p, 2))
            * s.gamma(s.Rational(q, 2))
            / s.gamma(s.Rational(p + q, 2))
        )

    outer = s.simplify(2 * beta(3, 1) * beta(1, 2) * s.Rational(2, 3) * beta(6, 3))
    check("control", outer - 64 * s.pi / 315)
    return str(outer)


if __name__ == "__main__":
    identities()
    print(
        json.dumps(
            dict(
                cores={k: graph(k) for k in (1, 2)},
                cycle_determinants=periods(),
                positive=control(),
                identities=tests,
            ),
            indent=2,
        )
    )
