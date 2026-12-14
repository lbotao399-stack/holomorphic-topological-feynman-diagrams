"""Direct terminal edge, twelve integrations on cores 50, 56 and 59."""

from itertools import combinations, product
from pathlib import Path
import json
import sympy as sp
import networkx as nx
from fiber import entries, grounded

here = Path(__file__).resolve().parent


def ordered(a, b):
    return tuple(sorted((a, b)))


def chords(edges):
    graph = nx.Graph(edges)
    graph.add_nodes_from(sum(edges, ()))
    return [
        [edges.index(e) for e in edges if not tree.has_edge(*e)]
        for tree in nx.SpanningTreeIterator(graph)
    ]


def poly(words, values):
    return sum(sp.prod(values[i] for i in word) for word in words)


def check(k, edges, tri):
    # order of exterior terminals, then order at inner tips of the two pendants
    t, v = (
        {
            50: ((3, 4, 9), (8, 7, 9)),
            56: ((1, 9, 3), (6, 2, 3)),
            59: ((1, 9, 3), (6, 2, 3)),
        }
    )[k]
    T = [ordered(*q) for q in combinations(tri, 2)]
    for i in t:
        (e,) = [ordered(i, j) for j in tri if ordered(i, j) in edges]
        T.append(e)
    link = [ordered(t[0], v[0]), ordered(t[1], v[1]), ordered(t[0], t[1])]
    ext = [e for e in edges if e not in T + link]
    if k == 50:
        assert set(ext) == {ordered(a, b) for a in [0, 1] for b in v}
    else:
        perm = {56: (6, 3, 2, 4, 5), 59: (6, 2, 3, 4, 5)}[k]
        m = dict(zip((0, 3, 7, 5, 2), perm))
        assert set(ext) == {
            ordered(m[i], m[j])
            for i, j in [(0, 5), (3, 5), (2, 5), (2, 7), (2, 3), (0, 7)]
        }
    K = T[:3] + [ordered(-1, (set(e) & set(tri)).pop()) for e in T[3:]]
    big, small, inner = map(chords, [edges, ext, K])
    base = {e: sp.Integer(edges.index(e) + 1) for e in edges}
    ks = 0
    for i, j in product(range(3), repeat=2):
        values = {
            e: w * (1 + i * (e in ext) + j * (e in link)) for e, w in base.items()
        }
        X, F = grounded(ext, [values[e] for e in ext], v)
        assert F == poly(small, [values[e] for e in ext])
        A, B, C = entries(X)
        P, Q, w = [values[e] for e in link]
        a, b = A + P, B + Q
        S = a + b + w
        h = [a * w / S, b * w / S, C + a * b / S]
        HH, U = grounded(ext + link, [values[e] for e in ext + link], t)
        assert list(entries(HH)) == h and F * S == U
        X1, Y, L = h[0] / h[2], h[1] / h[2], h[2] / C
        D = X1 * Y + X1 + Y
        J = D * L - X1 - Y
        assert (J / Y, J / X1, L * J / (L - 1)) == (a / C, b / C, w / C)
        assert D * L > X1 + Y + max(X1 * Y, A * Y / C, B * X1 / C)
        if not i + j:
            receipt = dict(
                arms=list(map(str, [A, B, C])),
                h=list(map(str, h)),
                outer=int(U),
                trees=[len(big), len(small), len(inner)],
            )
        for q in product((1, 2), repeat=6):
            for e, l in zip(T, q):
                values[e] = sp.Integer(l)
            aug = [values[e] for e in T]
            aug[3:] = [z + m for z, m in zip(aug[3:], h)]
            assert poly(big, [int(values[e]) for e in edges]) == F * S * poly(
                inner, aug
            )
            ks += 1
    receipt["checks"] = ks
    return receipt


def scale():
    x, y, L, r = sp.symbols("x y L r", positive=True)
    D = x * y + x + y
    Q = D * L - x - y
    V = sp.Matrix([Q / y, Q / x, L * Q / (L - 1)])
    assert sp.factor(
        V.jacobian([x, y, L]).det() * x**2 * y**2 * (L - 1) ** 2 / (L * Q**3)
    ) in (-1, 1)
    assert sp.factor(sum(V) * x * y * (L - 1) / Q**2) == 1
    LL = 1 / (1 - r * r)
    Z = x * y + (x + y) * r * r
    assert (
        sp.factor(
            (L ** (-31) * (L - 1) ** 11 / Q**24).subs(L, LL) * LL.diff(r) ** 2
            - 4 * r**24 * (1 - r * r) ** 40 / Z**24
        )
        == 0
    )
    assert sp.factor(Q.subs(L, LL) - Z / (1 - r * r)) == 0
    assert sp.factor((L / (L - 1)).subs(L, LL) - 1 / r**2) == 0
    return sum(min(d, 6) + 1 for i in range(21) for d in range(21 - i))


def controls():
    u, b = sp.symbols("u b", positive=True)
    f = sp.sqrt(2) * sp.atanh(1 / sp.sqrt(2 * (1 + u * u))) - 1 / sp.sqrt(1 + u * u)
    t = u / sp.sqrt(1 + u * u)
    assert sp.simplify((u * f + t - sp.atan(t)).diff(u) - f) == 0
    J = 1 - sp.pi / 4 + sp.atan(1 / sp.sqrt(2)) - sp.sqrt(2) * sp.log(3) / 2
    assert (
        sp.simplify(
            1
            - sp.pi / 4
            - (u * f + t - sp.atan(t)).subs(u, 1).rewrite(sp.log).expand(complex=True)
            - J
        )
        == 0
    )
    U = sp.asinh(sp.sqrt(2 * b)) / sp.sqrt(2)
    H = 1 + 2 * b
    a = [
        U,
        (sp.sqrt(b * H) - U) / 2,
        (H ** sp.Rational(5, 2) / 5 - 2 * H ** sp.Rational(3, 2) / 3 + sp.sqrt(H)) / 4,
    ]
    integrands = [1 / (2 * sp.sqrt(b * H)), sp.sqrt(b / H), b * b / sp.sqrt(H)]
    for q, w in zip(a, integrands):
        assert sp.simplify(q.diff(b) - w) == 0
    terms = [
        sp.simplify((q.subs(b, 1) - q.subs(b, 0)) / c) for q, c in zip(a, [1, 8, 8])
    ]
    return dict(shape=str(J), core=list(map(str, terms)))


if __name__ == "__main__":
    cores = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    rows = json.loads((here / "fiber.json").read_text())["cores"]
    out = {
        k: check(k, list(map(tuple, cores[k]["edges"])), rows[str(k)]["triangle"])
        for k in (50, 56, 59)
    }
    print(json.dumps(dict(cores=out, moments=scale(), controls=controls()), indent=2))
