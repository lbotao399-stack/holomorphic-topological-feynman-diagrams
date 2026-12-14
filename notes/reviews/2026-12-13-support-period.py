"""Independent exact integrals of the four-mark ladder, through five loops."""

from pathlib import Path
from itertools import combinations
from math import factorial, prod
from fractions import Fraction as F
import json, sys
import networkx as nx

base = Path(__file__).resolve().parents[2] / "explore" / "circuit-general"
sys.path.insert(0, str(base / "bulk3-angular"))
import direct

sys.path.insert(0, str(base / "twistor-wheel-periods"))
from wheel_terms import WheelReduction
from earlier import star
from star import A, B, D


def record(d):
    hubs, path = {
        1: ((0, 1), (2,)),
        2: ((0, 1), (2, 3)),
        3: ((0, 1), (3, 2, 4)),
        4: ((2, 3), (0, 1, 4, 5)),
    }[d]
    edges = {}

    def put(u, v, h):
        key = tuple(sorted((u, v)))
        edges[key] = edges.get(key, 0) + h

    put(*hubs, 2)
    for i in path:
        for x in hubs:
            put(x, i, 1)
    for i, j in zip(path, path[1:]):
        put(i, j, d)
    put(hubs[1], path[0], d)
    for h in hubs:
        put(h, path[-1], d + 1)
    beta = 1
    for value in edges.values():
        beta *= factorial(value - 1)
    factor = F(
        (-1) ** d * factorial(d - 1) * factorial(d) ** 2 * factorial(d - 1) ** (d - 1),
        beta,
    )
    q = d + 4
    order = sorted(edges)
    terms = []
    for fs in combinations(order, d):
        g = nx.Graph(fs)
        g.add_nodes_from([*hubs, *path])
        if nx.number_connected_components(g) != 2:
            continue
        if not nx.has_path(g, *hubs) or nx.has_path(g, hubs[0], path[-1]):
            continue
        p = tuple(q - edges[e] - int(e in fs) for e in order)
        assert min(p) > 0 and sum(p) == q * (2 * d - 1)
        terms.append([p, factor.numerator])
    return dict(q=q, terms=terms, core_edges=order, denominator=factor.denominator)


def right(q, edges, powers):

    values = dict(zip(edges, powers))
    u, v, w = (values.pop((i, 5)) for i in [2, 3, 4])
    assert u + v + w >= 2 * q
    poly, a, b, d = star(q, u, v, w)
    assert d == 0
    for (i, j, k, l, m), coef in poly.terms():
        assert k == l == m == 0 and coef > 0
        p = values.copy()
        p[2, 4] += a - i
        p[3, 4] += b - j
        p[2, 3] += u + v + w - q - (a - i) - (b - j)
        assert sum(p.values()) == 4 * q and 0 < min(p.values()) <= max(p.values()) < q
        perm = [3, 2, 0, 1, 4]
        rem = {tuple(sorted((perm[i], perm[j]))): x for (i, j), x in p.items()}
        yield rem, coef


def plane_period(d, rec):
    from earlier import ctx, fmpq, plane, reduce_plane, evaluate, norm

    q = d + 4
    z = ctx.constant(0)
    A0 = B0 = D0 = 0
    for alpha, v in rec["terms"]:
        powers = tuple(q - x for x in alpha)
        fac = fmpq(
            v * prod(factorial(p - 1) for p in powers),
            rec["denominator"] * factorial(q - 1),
        )
        terms = (
            right(q, rec["core_edges"], powers)
            if d == 4
            else [(dict(zip(rec["core_edges"], powers)), 1)]
        )
        for p, c in terms:
            xyz = ctx.constant(fac * c)
            a, b, h = p[0, 2], p[1, 2], 0
            for leaf in [3, 4]:
                poly, i, j, k = star(q, p[0, leaf], p[1, leaf], p[2, leaf])
                xyz *= poly
                a += i
                b += j
                h += k
            aa = max(a, A0)
            bb = max(b, B0)
            hh = max(h, D0)
            z = z * A ** (aa - A0) * B ** (bb - B0) * D ** (hh - D0) + xyz * A ** (
                aa - a
            ) * B ** (bb - b) * D ** (hh - h)
            A0, B0, D0 = aa, bb, hh
    z, a, b, h = norm(z, A0, B0, D0)
    terms = (
        (int(i) - a, int(j) - b, -h, int(n), int(s), int(t), str(c))
        for (i, j, s, t, n), c in z.terms()
    )
    return {
        k: F(str(value)) for k, value in evaluate(reduce_plane(plane(q, terms))).items()
    }


def evaluate(d):
    rec = record(d)
    terms = rec["terms"]
    edges = rec["core_edges"]
    den = rec["denominator"]
    q = rec["q"]
    if d == 1:
        z = {
            "1": sum(
                F(v * prod(factorial(x - 1) for x in p), den * factorial(q - 1))
                for p, v in terms
            )
        }
    if d == 2:
        z = {
            ("z" + str(w) if w else "1"): F(v) / den
            for w, v in WheelReduction(edges).integrate(terms, q).items()
        }
    if d >= 3:
        z = plane_period(d, rec)
    return dict(
        d=d,
        forests=len(terms),
        denominator=den,
        channels={k: str(v) for k, v in z.items() if v},
    )


if __name__ == "__main__":
    for d in range(1, 5):
        print(json.dumps(evaluate(d)), flush=True)
