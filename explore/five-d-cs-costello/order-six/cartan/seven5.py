"""Two exterior integrations with fixed four-terminal shape on marked cores 1, 2."""

from collections import Counter
from itertools import combinations, product
import json
from math import prod
from pathlib import Path

import networkx as nx
import sympy as sp

here = Path(__file__).resolve().parent
z = sp.Symbol("z", positive=True)
R = sp.Rational


def first():
    f, s, k, m, P, Q = sp.symbols("f s k m P Q", positive=True)
    b = (s * (1 + m * k) - f * (1 + k)) / (m - 1)
    a = f * (1 + k) - b
    g = (a, b, P * k, a * b / Q, a * k, m * b * k)
    F = (1 + k) * z + a + b
    M = b * k * ((1 + m * k) * z + a + m * b)
    lengths = {
        3: (m - 1) * b * k * z / (F * M),
        4: k * z / M,
        5: b / M,
        6: 1 / F,
        9: z / (a * F),
        8: 1 / (k * (P - z)),
        11: Q * z / (a * b * (z - Q)),
    }
    V = z**2 * Q / (a**2 * b * k * F * M * (P - z) * (z - Q))
    J = (
        z**4
        * (1 + k)
        * (1 + m * k)
        / (a**3 * (m - 1) * F**3 * M**3 * (P - z) ** 2 * (z - Q) ** 2)
    )
    return dict(
        parameters=[f, s, k, m, P, Q, z],
        values=[R(8, 3), R(23, 9), 2, 4, 3, 1, 2],
        conductances=g,
        shape=(1 - P / Q) / (m - P / Q),
        T=lengths,
        V=V,
        J=J,
    )


def second():
    u, v, p, q, L, G = sp.symbols("u v p q L G", positive=True)
    a = v * (1 + p) / p
    b = a * p
    c = u * (1 + q) / q
    d = c * q
    e = (b * c - L * a * d) / (G * (1 - L))
    g = (a, b, e, G, c, d)
    H = c * d + (c + d) * z
    D = a * b + (a + b) * (G - z)
    lengths = {
        3: d / H,
        4: c / H,
        5: z / H,
        6: (G - z) / D,
        9: b / D,
        10: a / D,
        8: 1 / e,
    }
    V = 1 / (H * D * e)
    J = a**2 * c**2 * (b * c - a * d) / (u * v * G * (1 - L) ** 2 * H**3 * D**3 * e**2)
    return dict(
        parameters=[u, v, p, q, L, G, z],
        values=[4, 5, 3, 2, R(1, 3), 1, R(1, 3)],
        conductances=g,
        shape=L,
        T=lengths,
        V=V,
        J=J,
    )


def laplacian(edges, T):
    L = sp.zeros(8, 8)
    for i, w in T.items():
        u, v = edges[i]
        L[u, u] += sp.S.One / w
        L[v, v] += sp.S.One / w
        L[u, v] -= sp.S.One / w
        L[v, u] -= sp.S.One / w
    return L


def fiber(T, V, variables):
    # Separate factors in the z variable without specializing the other data.
    roots = {}
    for i, v in T.items():
        mult = Counter()
        for h in sp.fraction(V * v):
            for g, k in sp.factor_list(h, z)[1]:
                g = sp.Poly(g, z)
                assert g.degree() == 1
                r = sp.factor(-g.nth(0) / g.nth(1))
                assert not r.has(
                    variables[2] if variables[0].name == "f" else variables[3]
                )
                mult[r] += k
        branch = [str(w) for w, k in mult.items() if k % 2]
        if len(branch) % 2:
            branch.append("infinity")
        roots[i] = sorted(branch)
    return dict(sorted(roots.items()))


def check(core, parameters, values, conductances, shape, T, V, J):
    edges = json.loads((here / "fractions5.json").read_text())["cores"][core]["edges"]
    record = json.loads((here / "adjacent5.json").read_text())["cores"][str(core)]
    arms = record["integrated"]
    assert sorted(set(T) | set(arms)) == list(range(12))
    marks = {int(i): n for i, n in record["marked"].items()}
    assert set(marks) <= set(T)
    assert sum(marks.values()) == record["total"]
    subs = dict(zip(parameters, map(sp.sympify, values)))

    def ev(v):
        return sp.cancel(v.subs(subs))

    terms = [2, 3 if core == 1 else 4, 6, 7]
    inside = [1, 4 if core == 1 else 3]
    lengths = {i: ev(t) for i, t in T.items()}
    assert min(lengths.values()) > 0
    J0 = sp.Matrix(list(T.values())).jacobian(parameters).subs(subs).det()
    assert abs(J0) == ev(J) > 0
    L = laplacian(edges, lengths)
    H = L.extract(inside, inside)
    X = L.extract(terms, inside)
    S = L.extract(terms, terms) - X * H.inv() * X.T
    tau = S[:3, :3].det()
    assert prod(lengths.values()) * H.det() == ev(V)
    assert tuple(-S[i, j] for i, j in combinations(range(4), 2)) == tuple(
        map(ev, conductances)
    )
    a, b, e, t, c, d = conductances
    assert sp.cancel(b * c - e * t - shape * (a * d - e * t)) == 0
    mat = S[:3, :3].inv()
    mu = mat[1, 1] - mat[0, 1]
    nu = mu + mat[0, 2] - mat[1, 2]
    xi = mat[1, 1] - mat[1, 2]
    assert (nu - mu) / (xi - mu) == ev(shape)
    assert min(mu, nu, xi) > 0 and len({mu, nu, xi}) == 3
    # Test the full cycle determinant at all multilinear interpolation nodes.
    cots = []
    for cut in combinations(range(12), 5):
        G = nx.Graph(e for j, e in enumerate(edges) if j not in cut)
        if len(G) == 8 and nx.is_tree(G):
            cots.append(cut)
    assert len(cots) == record["pencils"]["trees"]
    for weights in product([1, 2], repeat=5):
        t = lengths | dict(zip(arms, weights))
        U = sum(prod(t[e] for e in cut) for cut in cots)
        R = laplacian(edges, {i: t[i] for i in arms})
        for i, j in product(range(4), repeat=2):
            R[terms[i], terms[j]] += S[i, j]
        h = R.extract([0, 5, *terms[:3]], [0, 5, *terms[:3]]).det()
        assert U == ev(V) * prod(weights) * h
    constant = sum(prod(lengths[e] for e in cut) for cut in cots if set(cut) <= set(T))
    assert constant == ev(V)
    roots = fiber(T, V, parameters)
    assert set(map(len, roots.values())) == ({4} if core == 1 else {2})
    return dict(
        terms=sum(marks.values()),
        marks=marks,
        branches=roots,
        conductances=list(map(lambda h: str(ev(h)), conductances)),
        terminal_tree=str(tau),
        constant=str(constant),
        jacobian=str(abs(J0)),
        shape=str(ev(shape)),
        cotrees=len(cots),
        tests=32,
    )


def transport():
    r, y, L = sp.symbols("r y L", positive=True)
    m = sp.Function("mu")(r)
    h = sp.Function("D")(r)
    d = h.diff(r) / h
    F = d * (y + m) - m.diff(r)

    def W(f):
        return f.diff(r) + F * f.diff(y)

    roots = (y + m, y + m + L * h, y + m + h)
    assert all(sp.cancel(W(a) - d * a) == 0 for a in roots)
    for j in (0, 1):
        weight = -(2 * j) * W(roots[0]) / roots[0] - sum(W(t) / t for t in roots)
        assert sp.cancel(weight + 2 * F.diff(y) + (2 * j + 1) * d) == 0
    return 2


def control():
    data = second()
    u, v, p, q, L, G, z = data["parameters"]
    section = {u: R(1, 2), v: R(1, 2), p: 1, L: R(1, 2), G: 1}

    def fixed(t):
        return sp.factor(t.subs(section))

    # Square both sides on the positive support, so the Jacobian sign drops.
    actual = fixed(data["T"][3] ** 4 * data["T"][8] * data["J"] ** 2 / data["V"] ** 5)
    target = 4 * (1 - q) ** 2 / q / ((R(1, 2) + z) ** 5 * (R(3, 2) - z))
    assert sp.cancel(actual - target) == 0
    w = sp.symbols("w", positive=True)
    x = 2 / (1 + w * w) - R(1, 2)
    assert (
        sp.cancel(
            (target * q / (4 * (1 - q) ** 2)).subs(z, x) * x.diff(w) ** 2
            - (1 + w * w) ** 2 / 4
        )
        == 0
    )
    assert x.subs(w, sp.sqrt(3)) == 0 and x.subs(w, 1 / sp.sqrt(3)) == 1
    I = sp.integrate((1 + w**2) / 2, (w, 1 / sp.sqrt(3), sp.sqrt(3)))
    B = sp.integrate(2 * (1 - w**2), (w, 0, 1)) + sp.integrate(
        2 * (w**2 - 1), (w, 1, sp.sqrt(2))
    )
    ans = sp.factor(2 * I * B)
    assert sp.simplify(ans - 88 * (4 - sp.sqrt(2)) / (27 * sp.sqrt(3))) == 0
    return dict(z=str(I), q=str(B), seven=str(ans))


if __name__ == "__main__":
    rows = [check(1, **first()), check(2, **second())]
    print(
        json.dumps(
            dict(cores=rows, transports=transport(), control=control()), indent=2
        )
    )
