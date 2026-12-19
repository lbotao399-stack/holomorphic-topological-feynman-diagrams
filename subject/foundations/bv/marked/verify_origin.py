"""Heat mark, contracted position forms and the two cycle orders."""

from fractions import Fraction as F
from math import comb, prod
from random import Random

import sympy as sp
from flint import fmpz_mat

from verify_marked import Graph, polygon
from htk import brute
from htk.graph import banana, fan, glued_polygons, ladder


def exterior(g, h, currents, mark):
    # Heat edge has h rows. For every other edge the interior product
    # of its h-form is an (h-1)-form, decomposed at a nonzero coordinate.
    rows = []
    factor = F(1)
    for e, row in enumerate(g.incidence()):
        block = [[a * int(i == k) for a in row for k in range(h)] for i in range(h)]
        if e == mark:
            rows.extend(block)
            continue
        y = currents[e]
        pivot = next(i for i, a in enumerate(y) if a)
        factor *= (-1) ** pivot * F(y[pivot]) ** (2 - h)
        rows.extend(
            [
                [
                    y[pivot] * a - y[i] * b
                    for a, b in zip(block[i], block[pivot], strict=True)
                ]
                for i in range(h)
                if i != pivot
            ]
        )
    assert len(rows) == g.root * h
    return factor * int(fmpz_mat(rows).det())


def replay(g, h, rng):
    labels = list(range(g.nv))
    rng.shuffle(labels)
    edges = [
        (labels[v], labels[w]) if rng.randrange(2) else (labels[w], labels[v])
        for v, w in g.edges
    ]
    rng.shuffle(edges)
    g = Graph(g.nv, edges)
    t = [rng.randrange(1, 6) for _ in edges]
    b = sp.Matrix(g.incidence())
    lap = b.T * sp.diag(*(1 / sp.Integer(z) for z in t)) * b
    u = F(lap.det()) * prod(t)
    # Choose potentials divisible by all times. Their induced sources
    # are used on the separate Kirchhoff side of the comparison.
    phi = sp.Matrix(g.root, h, lambda i, j: 60 * rng.randrange(-1009, 1010))
    currents = [
        [int(a) // s for a in row] for row, s in zip((b * phi).tolist(), t, strict=True)
    ]
    sources = [[F(a) for a in row] for row in (lap * phi).tolist()]
    reduced = brute.density(g, t, sources, T=0, check_basic=True).coeff
    assert reduced
    target = (-1) ** (comb(h, 2) * comb(g.loops, 2)) * reduced
    for j in range(g.ne):
        raw = exterior(g, h, currents, j) / u**h
        positive = (-1) ** ((h + 1) * j) * raw / t[j]
        assert positive == (-1) ** ((h - 1) * comb(h * g.loops, 2)) * target
        # Use the uncontracted dX - X dt/t forms, with times last.
        s = (-1) ** (h * (g.ne - 1) + (h - 1) * comb(g.ne - 1, 2) + h * j)
        assert s * raw == (-1) ** (j + h * g.loops) * t[j] * target
    return g.ne


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    rng = Random(308192)
    for h in range(1, 9):
        graphs = [polygon(h + 1), glued_polygons(h)[0]]
        if h == 1:
            graphs.extend(banana(i + 1) for i in range(3, 10))
        if h == 2:
            graphs.extend(fan(i) for i in range(3, 8))
        if h == 3:
            graphs.extend(ladder(i)[0] for i in range(3, 7))
        count = sum(replay(g, h, rng) for g in graphs)
        print(
            "H",
            h,
            "loop orders",
            len(graphs),
            "nonzero marked facets",
            count,
            flush=True,
        )


if __name__ == "__main__":
    main()
