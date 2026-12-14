"""Check the two sector charts, moving cubic transport and a complete elliptic moment."""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import sympy as S

here = Path(__file__).resolve().parent
tests = Counter()


def eq(group, value):
    diff = S.factor(S.cancel(value))
    assert diff == 0, diff
    tests[group] += 1


def graph():
    edges = json.loads((here / "fractions5.json").read_text())["cores"][0]["edges"]
    rows = json.loads((here / "fold.json").read_text())["five"]["0"]["marked"]
    graph = nx.Graph(edges)
    perms = sorted(
        tuple(edges.index(sorted((p[i], p[j]))) for i, j in edges)
        for p in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter()
    )
    cotrees = {
        tuple(i for i in range(12) if i not in tree)
        for tree in combinations(range(12), 7)
        if nx.is_tree(nx.Graph([edges[k] for k in tree]))
    }
    assert len(cotrees) == 363 and len(perms) == 12
    for p in perms:
        assert {tuple(sorted(p[k] for k in cut)) for cut in cotrees} == cotrees
    mark = {int(k): n for k, n in rows.items() if int(k) < 6}
    assert sum(mark.values()) == 14
    chosen = {k: [n, next(p for p in perms if p[k] == 0)] for k, n in mark.items()}
    swap = next(p for p in perms if p[:6] == (0, 2, 1, 3, 5, 4))
    return dict(
        automorphisms=len(perms),
        cotrees=len(cotrees),
        exterior_marks=chosen,
        sector_swap=swap,
    )


H, G, K, w, z, r, t, q, p, m, x, y, j, ell, a, b, c = S.symbols(
    "H G K w z r t q p m x y j ell a b c", positive=True
)


def stars():
    A = (1 + r) * w
    B = G + K - A
    C = (G - r * w) * (K - w)
    W = H * (1 + r) + r * w
    Y = H * B + C
    T = H * (G + K) + G * K
    psi = H * (1 + r) ** 2 + G + r**2 * K
    Q = w * ((1 + r) * T - psi * w)
    eq("splits", Q - A * Y - r * w**2 * B)
    eq("splits", H * Q + r * w**2 * C - w * W * Y)
    eq("splits", S.Matrix([r * w, w]).jacobian([r, w]).det() - w)
    M = (H + G + r * H) * (H + (H + K) * r)
    vals = [
        (0, G * K),
        ((G + K) / (1 + r), -((G - r * K) ** 2) / (1 + r) ** 2),
        (-H * (1 + r) / r, M / r),
        ((1 + r) * T / psi, -((G - r * K) ** 2) * M / psi**2),
    ]
    for u, v in vals:
        eq("residues", C.subs(w, u) - v)
    eq("residues", S.expand(C).coeff(w, 2) - r)
    eq("residues", Q.subs(w, K) - K * (H + (H + K) * r) * (G - r * K))
    eq("residues", (C * (G + H - r * w) + H * (G - r * w) ** 2) - (G - r * w) * Y)
    scaling = {G: H * (x - 1), K: H * (y - 1), r: x * t}
    for lhs, rhs in [
        (psi, H * x * (1 + 2 * t + c * t**2)),
        (M, H**2 * x * (1 + t) * (1 + c * t)),
        (Y.subs(w, H * y * j), H**2 * (c * (1 - y * t * j) * (1 - j) - 1)),
        (
            r * Q.subs(w, K),
            H**3
            * x**2
            * (y - 1) ** 2
            * t
            * (1 + c * t)
            * ((x - 1) / (x * (y - 1)) - t),
        ),
    ]:
        eq("scale", lhs.subs(scaling) - rhs.subs(c, x * y))
    eq(
        "scale",
        (1 - y * t * j - p).subs(
            {j: 1 - 1 / (c * p), t: c * p * (1 - p) / (y * (c * p - 1))}
        ),
    )
    eq(
        "scale",
        c * (1 - p) * p
        - y * t * (c * p - 1)
        - (-c * p**2 + c * (1 - y * t) * p + y * t),
    )
    # Lower and upper angular evaluations in the normalized w kernels.
    scale = S.Symbol("scale")
    for h2, normalizer, factor in [
        ((G + K) / (w**2 * B), (G + K) / (1 + r), scale / (w**2 * (scale - w))),
        (psi / Q, (1 + r) * T / psi, 1 / (w * (scale - w))),
    ]:
        eq("transport", h2 - factor.subs(scale, normalizer))
        E = w / scale
        eq(
            "transport",
            (factor.diff(scale) + E * factor.diff(w)) / factor + 2 * E.diff(w),
        )
    # Positive density after z differentiation, before w differentiation.
    h = r * w / (1 + r)
    L = Y / B
    J, U = S.symbols("J U")
    F = z * (J + U) / (U * (J - z))
    den = B * (H - z) + C
    g2 = w**2 / (4 * (1 + r) ** 2 * (z + h) ** 2 * z * den)
    eq(
        "control",
        F.diff(z) ** 2 / (4 * F * (1 + F) ** 2)
        - U * (J + U) / (4 * z * (J - z) * (z + U) ** 2),
    )
    eq("control", h * (L + h) * B * (1 + r) ** 2 - r * Q)
    eq("control", den - B * (L - z))
    eq("control", S.factor(g2.diff(w) / g2) - 2 * z / (w * (z + h)) + den.diff(w) / den)
    Fq = (K**2 / (r * Q.subs(w, K))).subs(r, (G / K) * q) * (G / K) ** 2
    eq("control", Fq - 1 / (H * q * (1 - q) * (1 + G * (H + K) * q / (H * K))))


def legendre():
    D = q * (1 - q) * (1 - m * q)
    d = D.subs(q, p)
    # d_p of normalized kernel after multiplication by sqrt(D(q)D(p)).
    lhs = d.diff(p) / (2 * (q - p)) + d / (q - p) ** 2
    exact = D / (q - p) ** 2 - D.diff(q) / (2 * (q - p))
    eq("legendre", lhs - exact - m * (q - p) / 2)
    eq(
        "legendre",
        (d.diff(m) / d - D.diff(m) / D) / (q - p) - 1 / ((1 - m * p) * (1 - m * q)),
    )
    # Complete K' and E' identities. Derivative of sqrt(D)/(1-mq).
    prim = D.diff(q) / (2 * (1 - m * q)) + m * D / (1 - m * q) ** 2
    eq("legendre", 1 / (1 - m * q) - (1 - m * q) / (1 - m) + 2 * m * prim / (1 - m))
    eq("legendre", (1 - m * q) - 1 + m * q)
    # First row of the two-period system implies the K equation.
    K1, K2 = S.symbols("K1 K2")
    E = (1 - m) * K1 + 2 * m * (1 - m) * K2
    K3 = (K1 / 4 - (1 - 2 * m) * K2) / (m * (1 - m))
    eq("legendre", E.diff(m) + E.diff(K1) * K2 + E.diff(K2) * K3 - (E - K1) / (2 * m))


def control():
    e = a * b + a + b
    b0 = c / (1 + a) - 1
    eq("control", e.subs(b, b0) - c + 1)
    eq("control", S.Matrix([a, b0]).jacobian([a, c]).det() - 1 / (1 + a))
    u = (a * (1 + b) / b).subs(b, b0)
    eq("control", u - c * a / (c - 1 - a))
    eq("control", u.diff(a) - c * (c - 1) / (c - 1 - a) ** 2)
    # u -> m = u/(1+u). Integrate in m first at fixed q.
    g = q * (1 - m) / (1 - m * q)
    eq("control", g.diff(m) ** 2 * (1 - m) * (1 - m * q) / (q * g * (1 - g) ** 2) - 1)
    eq("control", g.diff(m) + q * (1 - q) / (1 - m * q) ** 2)
    # q = t², t = sin(theta), j = tan(theta).
    eq(
        "control",
        1 / ((1 + j**2) * (1 - ell**2 * j**2 / (1 + j**2)))
        - 1 / (1 + (1 - ell**2) * j**2),
    )
    mass = S.pi * S.asin(1)
    # Both optional exponents of the inner control are zero.
    beta1 = S.gamma(S.Rational(1, 2)) * S.gamma(S.Rational(3, 2)) / S.gamma(2)
    beta2 = S.gamma(2) ** 2 / S.gamma(4)
    bare = S.Rational(4, 15) * beta1 * 3 * beta2 / (x ** S.Rational(3, 2) * H**2)
    weighted = S.simplify(bare * 8 / (3 * S.pi) * S.sqrt(H / x))
    eq("control", weighted - 8 / (45 * x**2 * H ** S.Rational(3, 2)))
    ten = S.simplify(
        weighted
        * S.pi
        * S.sqrt(H)
        * H ** S.Rational(9, 2)
        * x**2
        * mass
        / H ** S.Rational(7, 2)
    )
    last = S.simplify(
        ten * S.gamma(S.Rational(9, 2)) * S.gamma(S.Rational(1, 2)) / S.gamma(5)
    )
    eq("control", last - 7 * S.pi**4 / 288)
    return dict(elliptic_moment=str(mass), ten_over_E_power=str(ten), eleven=str(last))


if __name__ == "__main__":
    data = graph()
    stars()
    legendre()
    print(json.dumps(dict(graph=data, positive=control(), identities=tests), indent=2))
