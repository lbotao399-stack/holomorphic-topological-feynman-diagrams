"""Raw moment and volume checks for the two tight support families."""

import sys, json
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import factorial as fac, prod
from flint import fmpq as Q, fmpq_mat as M

base = (
    Path(__file__).resolve().parents[2]
    / "explore"
    / "circuit-general"
    / "bulk3-angular"
)
sys.path.insert(0, str(base))
import direct
from htk.spred import plan_generic, sp_reduce
from htk.graph import Graph


def planar(n):
    edges = [(i, i + 1) for i in range(n + 1)] + [(i, i + 2) for i in range(n)]
    g = Graph(n + 2, edges)
    red = sp_reduce(g, D=2, plan=plan_generic(g))
    src = [
        [int(i == 0) - int(i == 1), int(i == n) - int(i == n + 1)] for i in range(n + 2)
    ]
    dens = red.density(src, T=0, method="generic")
    y = red.currents(src)
    l, r = y[0][1], y[n][0]
    for i, j in product(range(4), repeat=2):
        v = dens.integrate(l**i * r**j)
        w = F(
            (-1) ** (n * (i + j)) * fac(i) * fac(i + 1) * fac(j) * fac(j + 1),
            fac(n + i) * fac(n + j) * fac(n + 1 + i + j),
        )
        assert v == w
    return dict(n=n, bare=str(dens.integrate()), checks=16)


def spatial(n):
    d = n - 1
    A = [0, *range(2, d + 3), 1]
    B = [0, *range(d + 3, 2 * d + 3), 1]
    C = [0, 2 * d + 3, 1]
    edges = [e for P in [A, B, C] for e in zip(P, P[1:])] + [
        (A[i + 1], B[i]) for i in range(1, d)
    ]
    assert len(edges) == 3 * n + 1
    inc = M(
        [[int(i == u) - int(i == v) for i in range(1, 2 * d + 4)] for u, v in edges]
    )
    chain = inc.tolist()
    tree = [i for i in range(len(edges)) if i not in [d + 2 + d, d + 2 + d + 2]][
        : 2 * d + 3
    ]
    assert len(tree) == inc.ncols()
    pinv = M([chain[i] for i in tree]).inv()
    chords = [i for i in range(len(edges)) if i not in tree]
    Z = M([chain[i] for i in chords]) * pinv
    cycles = M(
        [
            [
                1 if i == j else -Z[r, tree.index(i)] if i in tree else 0
                for i in range(len(edges))
            ]
            for r, j in enumerate(chords)
        ]
    )
    assert cycles * inc == M(n, inc.ncols())
    J = M(
        [
            [int(i == 0) - int(i == 2 * d + 3), int(i == d + 1), int(i == 2 * d + 2)]
            for i in range(len(edges))
        ]
    )
    records = []
    for a in [0, 1, 2]:
        r = [
            Q(1 + a * ((j * 7 + n) % 13), 1 + a * ((j * j + 3) % 11))
            for j in range(len(edges))
        ]
        g = M([[v / u for v in row] for row, u in zip(chain, r)])
        Y = g * (inc.transpose() * g).inv() * inc.transpose() * J
        block = M(
            [
                [cycles[i, j] * Y[j, k] for j in range(3 * n)]
                for i in range(n)
                for k in range(3)
            ]
        )
        U = (inc.transpose() * g).det() * prod(r)
        # The first vertex was omitted for the potential solve.
        # Return to last vertex grounded for the stacked orientation.
        Bcanonical = M(
            [[int(i == u) - int(i == v) for i in range(2 * d + 3)] for u, v in edges]
        )
        orient = M(Bcanonical.transpose().tolist() + cycles.tolist()).det()
        orient = 1 if orient > 0 else -1
        D = (-1) ** (3 * n + n * (n - 1) // 2) * orient * block.det() / (U**3 * r[-1])
        assert D, (n, a)
        # With injection at b_d and extraction at Q, the response
        # on the last upper edge is p3 times N/U.
        p1, p2, p3 = r[0], r[d + 1], r[2 * d + 2]
        R = prod(r[2 * d + 5 :])
        N = U * Y[d + 1, 2] / p3
        assert N > 0
        assert D == (-1) ** d * (p1 * p2 * p3 * R) ** (d - 1) * p2 * p3 * N / U ** (
            d + 4
        )
        records.append(str(D) if n < 5 else (1 if D > 0 else -1))
    return dict(n=n, density=records)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                plane=[planar(n) for n in range(1, 6)],
                space=[spatial(n) for n in range(2, 21)],
            ),
            indent=1,
        )
    )
