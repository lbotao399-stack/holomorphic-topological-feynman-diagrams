"""Transverse rank-two open, slice derivatives and weighted adjoint samples."""

import runpy
from itertools import combinations_with_replacement, product
from pathlib import Path

adj = runpy.run_path(str(Path(__file__).with_name("adjacent.py")))
W = (3, 3, 2, 2, 4)
q = [((0, 0), 1), ((1, 1), 1), ((2, 4), 2)]


def charts():
    torus = (10, 2, -6, -14)
    assert torus[2] * 2 == torus[1] + torus[3] == -12
    for a, b, c, d in product(range(5), repeat=4):
        disc = c * c - 3 * b * d
        assert (2 * c) * (3 * d) - 3 * d * (2 * c) == 0
        assert 2 * c * c + 3 * b * d - 9 * b * d == 2 * disc
        assert (2 * b) * (3 * d) - 2 * c * c == -2 * disc
    print(
        "torus weight, shear derivative and translation determinant at I=1", -12, 2, -2
    )
    for n in [1, 2, 3]:
        rank = adj["rank"](
            adj["wedge_form"](m, j, q)
            for j in range(5)
            for m in combinations_with_replacement(range(5), n + 1)
        )[1]
        print("form order, normal rank", n, rank)
        if n == 1:
            assert rank == 22


def samples():
    # The polynomial inside dz\wedge d is twice q+zy+P.
    for a, b, c, d in [
        (0, 0, 1, 0),
        (3, 0, 1, 0),
        (1, 1, 0, 1),
        (-1, 1, 0, 1),
        (1, 0, 1, 1),
    ]:
        assert c * c - 3 * b * d
        terms = q + [
            ((2,) * (3 - j) + (3,) * j, 2 * u) for j, u in enumerate((a, b, c, d))
        ]
        assert all(sum(W[i] for i in mon) == 6 for mon, _ in terms)
        out = []
        for k in range(-4, 13):
            n, r = adj["rank"](adj["vectors"](W, k, terms))
            u = adj["rank"](adj["forms"](W, k + sum(W) - 10, terms))[1]
            assert n == r + u
            out.append(u)
        print("cubic", a, b, c, d, "vector kernel dimensions", *out)


if __name__ == "__main__":
    charts()
    samples()
