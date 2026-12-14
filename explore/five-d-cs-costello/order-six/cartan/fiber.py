"""Response coordinates on the nine-edge residual networks of triangular cores."""

from itertools import combinations, product
from pathlib import Path
from math import prod
import json

import networkx as nx
import sympy as sp

here = Path(__file__).resolve().parent
# Vertex removed, neighbour of degree two after removal, other end of y.
choices = {
    50: (0, 7, 4),
    51: (0, 9, 1),
    56: (4, 5, 2),
    58: (0, 9, 1),
    59: (4, 5, 3),
    61: (3, 4, 8),
    62: (1, 5, 3),
    64: (2, 4, 3),
}


def routing(edges, terminals):
    graph = nx.Graph(edges)

    def path(vertices):
        flow = [0] * len(edges)
        for v, w in zip(vertices, vertices[1:]):
            e = tuple(sorted((v, w)))
            flow[edges.index(e)] += 1 if v < w else -1
        return flow

    (cycle,) = nx.cycle_basis(graph)
    tree = nx.minimum_spanning_tree(graph)
    return sp.Matrix(
        [path(cycle + cycle[:1])]
        + [path(nx.shortest_path(tree, v, terminals[-1])) for v in terminals[:2]]
    )


def grounded(edges, lengths, T):
    nodes = sorted(set(sum(edges, ())) - {T[-1]})
    L = sp.zeros(len(nodes))
    for (u, v), t in zip(edges, lengths):
        r = sp.Matrix([int(u == j) - int(v == j) for j in nodes])
        L += r * r.T / t
    ix = [nodes.index(j) for j in T[:2]]
    return L.inv().extract(ix, ix), sp.factor(L.det() * prod(lengths))


def star(t):
    a, b, c = t
    return sp.Matrix([[a + c, c], [c, b + c]])


def entries(Q):
    return sp.Matrix([Q[0, 0] - Q[0, 1], Q[1, 1] - Q[0, 1], Q[0, 1]])


def test(g, all_edges, tri):
    s, mid, v = choices[g]
    outer = [e for e in all_edges if not set(tri).intersection(e)]
    G = nx.Graph(outer)
    T = sorted(i for i, d in G.degree if d == 2)
    U = sorted(G[s])
    R = [e for e in outer if s not in e]
    assert len(R) == 6 and nx.is_connected(nx.Graph(R))
    assert mid in U and mid not in T and v in G[mid]
    stem = [tuple(sorted((s, i))) for i in U]
    pairs = [e for e in R if mid in e]
    assert len(pairs) == 2
    pairs.sort(key=lambda e: v not in e)
    r = [all_edges.index(e) + 1 for e in R]
    base = [all_edges.index(e) + 1 for e in stem]
    H, det = grounded(R + stem, r + base, T)
    E = routing(R, T)
    V = routing(R, U)[1:, :]
    K = E[:1, :].col_join(V)
    # In the mixed minor a monomial coefficient is the product of the two minors.
    beta = {}
    for I in combinations(range(6), 3):
        val = int(E[:, I].det() * K[:, I].det())
        if val:
            beta[I] = val
    i, j = [R.index(e) for e in pairs]
    assert beta and all(not (i in a and j in a) for a in beta)
    assert E[:, i] == E[:, j] or E[:, i] == -E[:, j]
    absent = all(i not in a for a in beta)
    assert absent == (g not in (51, 58))

    def inverse(t):
        L = sp.diag(*t)
        D = E * L * E.T - sp.diag(0, H)
        alpha = D.det()
        b = (E * L * K.T).det()
        J = V * L * E.T
        delta = entries(J * D.adjugate() * J.T - alpha * V * L * V.T)
        return sp.Matrix([alpha, b, *delta]), D, J

    def sample(u, w):
        t = r[:]
        t[i], t[j] = u, w
        return inverse(t)[0]

    c = sample(0, 0)
    p = sample(1, 0) - c
    q = sample(0, 1) - c
    h = sample(1, 1) - c - p - q
    assert h[0] == h[1] == 0 and p[0] == q[0] != 0 and (p[1] == 0) == absent
    assert all(
        c + p * u + q * w + h * u * w == sample(u, w)
        for u, w in product([1, 3, 5], [2, 4, 7])
    )
    assert sum(int(a1 != 0) for a1 in h) == 1
    checks = 0
    for u, w in product([0, 1, 2], [0, 1, 3]):
        t = r[:]
        t[i] += sp.Rational(u, 100)
        t[j] += sp.Rational(w, 100)
        row, D, J = inverse(t)
        alpha, b = row[:2]
        assert alpha > 0 and b
        tstar = [d / alpha for d in row[2:]]
        assert min(tstar) > 0
        Ustar = b**2 / alpha
        assert grounded(R + stem, t + tstar, T) == (H, Ustar)
        if not u and not w:
            assert (tstar, Ustar) == (base, det)
        X = (J * D.inv())[:, 1:]
        M = sp.Matrix.hstack(
            *(entries(X * star(z) * X.T) for z in sp.eye(3).columnspace())
        )
        assert abs(M.det()) == abs(b / alpha) ** 3
        checks += 1
    # Positive box in alpha, beta. All comparisons are rational.
    row, D, J = inverse(r)
    a0, b0 = row[:2]
    L = sp.Matrix.hstack(p[:2, :], q[:2, :])
    jac = abs(L.det())
    assert jac > 0
    l, u = sp.symbols("l u")
    a, b = a0 * (1 + l), b0 * (1 + u)
    t, w = sp.Matrix([r[i], r[j]]) + L.inv() * sp.Matrix([a0 * l, b0 * u])
    numerator = c + p * t + q * w + h * t * w
    assert sp.expand(numerator[0] - a) == sp.expand(numerator[1] - b) == 0
    disc = sp.factor(sp.discriminant(numerator[2 + U.index(mid)], u))
    square = all(n % 2 == 0 for pol, n in sp.factor_list(disc, l)[1]) and disc != 0
    assert sp.degree(disc, l) <= 2
    assert all(
        (
            sp.degree(numerator[k + 2], u) == 2
            if m == mid
            else sp.degree(numerator[k + 2], u) <= 1
        )
        for k, m in enumerate(U)
    )
    assert all(sp.Poly(d, l, u).total_degree() <= 2 for d in numerator)
    for power in range(1, 13):
        eps = sp.Rational(1, 10**power)
        radius = 2 * eps + eps**2

        def lower(f):
            return sum(
                v if I == (0, 0) else -abs(v) * radius ** sum(I)
                for I, v in sp.Poly(f, l, u).terms()
            )

        minimum = min(lower(f) for f in [t, w, *numerator[2:]])
        if minimum > 0:
            break
    assert minimum > 0
    control = 2 * eps**2 / (jac * abs(b0) * (1 + eps))
    # Mixed conductance coefficient, with alpha and beta varied independently.
    assert (
        sp.simplify(sp.diff(-2 * sp.sqrt(l) / u, l, u) - 1 / (sp.sqrt(l) * u**2)) == 0
    )
    box = dict(
        alpha=str(a0),
        beta=str(b0),
        jacobian=str(jac),
        epsilon=str(eps),
        positive_margin=str(minimum),
        control=str(control),
        discriminant=list(map(str, sp.Poly(disc, l).all_coeffs())),
        split=bool(square),
    )
    return dict(
        triangle=tri,
        box=box,
        chosen=[s, mid, v],
        terminals=T,
        neighbours=U,
        lengths=[all_edges.index(e) for e in pairs],
        removed=[all_edges.index(e) for e in stem],
        beta_terms=len(beta),
        independent=absent,
        metric=list(map(str, entries(H))),
        determinant=str(det),
        charts=checks,
        coefficients=[[str(a) for a in row] for row in zip(c, p, q, h)],
    )


def main():
    census = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    data = json.loads((here / "five_lengths.json").read_text())["cores"]
    out = {}
    for g in choices:
        E = list(map(tuple, census[g]["edges"]))
        out[g] = test(g, E, data[str(g)]["triples"][0])
    return dict(charts=sum(row["charts"] for row in out.values()), cores=out)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
