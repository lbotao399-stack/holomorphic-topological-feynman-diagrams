"""One remaining ratio on marked core 3. Verify charts and pole transport."""

import json
from pathlib import Path

import networkx as nx
import sympy as s

from nine5 import second
from triangle5 import controls as check_inner

here = Path(__file__).resolve().parent
S = lambda names: s.symbols(names, positive=True)


def zero(expr):
    value = s.factor(s.cancel(expr))
    assert value == 0, value


def graph_checks():
    edges = json.loads((here / "fractions5.json").read_bytes())["cores"][3]["edges"]
    marks = json.loads((here / "fold.json").read_bytes())["five"]["3"]["marked"]
    graph = nx.Graph(edges)
    autos = sorted(
        tuple(edges.index(sorted([d[i], d[j]])) for i, j in edges)
        for d in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter()
    )
    assert len(autos) == 4
    records = {}
    for old, new in [(2, 2), (6, 11), (7, 4), (8, 5), (9, 9), (10, 11)]:
        permutation = next(p for p in autos if p[old] == new)
        assert permutation[old] == new
        records[old] = [int(marks[str(old)]), new, autos.index(permutation)]
    assert sum(row[0] for row in records.values()) == sum(marks.values()) == 58
    # Rebuild the cotree polynomial without any star move.
    ts = s.symbols("t:12")

    def cotree(indices):
        return sum(
            s.prod(
                ts[indices[q]]
                for q, edge in enumerate(edges)
                if not tree.has_edge(*edge)
            )
            for tree in nx.algorithms.tree.SpanningTreeIterator(graph)
        )

    U = cotree(range(12))
    for permutation in autos:
        assert s.expand(U - cotree(permutation)) == 0
    # Match each choice of apex at every vertex of the inner length cube.
    T, V, J, terminals, args, values, pairs = second()
    axes = dict(zip(args, values))
    tau = sum(pairs[i] * pairs[(i + 1) % 3] for i in range(3))
    arm = {6: pairs[2] / tau, 4: pairs[1] / tau, 1: pairs[0] / tau}
    tests = 0

    def edge(i, j):
        return edges.index(sorted((i, j)))

    for apex, i, j in ((1, 6, 4), (4, 6, 1), (6, 1, 4)):

        def external(v):
            return next(
                e
                for e, ends in enumerate(edges)
                if v in ends and not set(ends) <= {1, 4, 6}
            )

        A = arm[i] + ts[external(i)]
        B = arm[j] + ts[external(j)]
        C = arm[apex]
        x = ts[edge(i, j)]
        d = A * B + C * (A + B)
        p, q, r = ts[edge(apex, i)], ts[edge(apex, j)], ts[external(apex)]
        W = (
            (x + A + B) * (p * q + q * r + r * p)
            + p * ((B + C) * x + d)
            + q * ((A + C) * x + d)
            + r * (A + B) * x
            + x * d
        )
        delta = (U.xreplace({ts[k]: val for k, val in T.items()}) - V * tau * W).subs(
            axes
        )
        poly = s.Poly(s.expand(delta), *[ts[k] for k in range(12) if k not in T])
        assert poly.is_zero
        tests += 2**6
    return dict(
        automorphisms=autos,
        marks=records,
        cotrees=len(s.Add.make_args(U)),
        inner_nodes=tests,
    )


def exterior():
    u, v, w, C, D, z = S("u v w C D z")
    R = u * v + (u + v) * w
    B = D - w
    K = D + v + v * w / u
    E = R / v
    N = u * D + v * D + u * v
    delta = R * B / u + K * z
    zero(u * K + v * B - N)
    zero(E + R * B / (u * K) - E * N / (u * K))
    A = R * B
    T = u * v * R * K
    for p in (v, w, C, u, D):
        f = u * K / (v * B)
        # derivative of atan(sqrt f) times sqrt(T/A)
        # Since f=N/(vB)-1, the logarithmic derivative form
        # needs no square roots after normalization.
        zero(
            s.diff(f, p) * v / (2 * (1 + f))
            - v * (s.diff(N, p) / N - s.diff(v * B, p) / (v * B)) / 2
        )
        zero(T / A - f * v**2)
    vals = {}
    for key, P, pairs, lead in [
        ("A", A, [(0, v), (-u * (D + v) / v, 1)], u + v),
        ("T", T, [(0, D + v), (D, v)], u + v),
    ]:
        record = []
        for pos, expected in pairs + [(s.oo, lead)]:
            val = P.subs(w, pos) if pos != s.oo else s.expand(P).coeff(w, 2)
            val = s.factor(val)
            rational = s.factor(val / expected)
            for t in s.fraction(rational):
                assert all(m % 2 == 0 for factor, m in s.factor_list(t, v)[1]), (t, v)
            record.append([str(pos), str(val), str(expected)])
            assert s.degree((C - v) * expected, v) <= 2
        vals[key] = record
    zero(s.diff(B / R, w) + N / R**2)
    zero(s.diff((E - z) / delta, z) + (R * B / u + K * E) / delta**2)
    return vals


def inner():
    a, b, B = S("a b B")
    h = B + a
    k = B + 1
    d = a * k + B
    for root in [1, B, h, k, B - 1, B + 2]:
        assert s.degree(root * (B - b), B) <= 2
    # Square of derivative of each boundary angle, in the written order.
    rows = [
        (a * a / d, "sinh", h, 1),
        (B**2 / (h * k), "tanh", h, k),
        (a * B / h, "tan", B, h),
        (a / (B * (a + 1)), "tan", B, 1),
        (a * k / B, "tan", B, k),
    ]
    out = []
    for t, kind, start, end in rows:
        sq = s.diff(t, B) ** 2 / (4 * t)
        sq /= dict(sinh=1 + t, tanh=(1 - t) ** 2, tan=(1 + t) ** 2)[kind]
        ratio = s.factor(sq * start / end)
        for f in s.fraction(ratio):
            assert all(m % 2 == 0 for p, m in s.factor_list(f, B)[1])
        out.append(str(ratio))
    zero(h * (a + 1) - a**2 - d)
    zero(h * k - B**2 - d)
    # Normalized transport of the simple poles on a general quadratic.
    x, y, p, t = S("x y p t")
    V = (t - y) * (t - p) / ((x - y) * (x - p))
    P = (t - x) * (t - y)
    zero(
        s.diff(V, t)
        + V * (-1 / (t - p) - s.diff(P, t) / (2 * P))
        + 1 / (2 * (t - x))
        - 1 / (2 * (p - x))
    )
    return out


def controls():
    a, b, h = S("a b h")
    E = a * b + a * h + b * h
    zero(s.Matrix([h / E, b / E, a / E]).jacobian([a, b, h]).det() ** 2 - E ** (-6))
    E = E.subs(h, 1)
    D, C, u = 1 / E, b / E, a / E
    beta = s.gamma(s.Rational(3, 2)) ** 2 / s.gamma(3)
    measure = E ** (-5) * E ** (-3) * E ** s.Rational(15, 2)
    few = measure * beta * C**2 * s.sqrt(D / u) / ((1 + a) ** 2 * E ** s.Rational(3, 2))
    zero(few - s.pi * b**2 / (8 * s.sqrt(a) * (1 + a) ** 2 * E**4))
    zero(s.diff(b**3 / (3 * a * E**3), b) - b * b / E**4)
    coeff = s.pi / (24 * a ** s.Rational(3, 2) * (1 + a) ** 5)
    ten = [s.Rational(8, 45) * coeff, s.pi**2 / 40 * coeff]
    eleven = [
        s.simplify(
            t
            * a ** s.Rational(3, 2)
            * (a + 1) ** 5
            * s.gamma(s.Rational(1, 2))
            * s.gamma(s.Rational(9, 2))
            / s.gamma(5)
        )
        for t in ten
    ]
    assert eleven == [7 * s.pi**2 / 3456, 7 * s.pi**4 / 24576]
    return dict(
        ten=list(map(str, ten)), eleven=list(map(str, eleven)), inner=check_inner()
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                graph=graph_checks(),
                exterior=exterior(),
                inner=inner(),
                control=controls(),
            ),
            indent=2,
        )
    )
