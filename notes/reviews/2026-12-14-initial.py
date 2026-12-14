"""The K4 leading volume, initial Laurent cancellations and first correction."""

from itertools import combinations
from fractions import Fraction as Q
from collections import Counter
from flint import fmpz_mat
import json

edges = list(combinations(range(4), 2))
w = [2, 2, 5, 8, 9, 3, 3, 11, 5, 9, 7, 2, 7, 11, 5, 4]
U = [
    (1,) + tuple(int(e not in T) for e in edges[:-1])
    for T in combinations(edges, 3)
    if len(set(sum(T, ()))) == 4
]
x = (2, 1, 1, 1, 1, 1)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def solve(M, x):
    return [Q(str(a)) for a, in M.solve(fmpz_mat([[v] for v in x])).tolist()]


def lower():
    for I in combinations(range(16), 6):
        M = fmpz_mat([U[i] for i in I])
        d = abs(int(M.det()))
        if d:
            y = solve(M, [2 * w[i] for i in I])
            g = [2 * h - dot(u, y) for h, u in zip(w, U)]
            if min(g) < 0:
                continue
            assert all(a.denominator == 1 for a in y) and g.count(0) == 6
            yield I, d, tuple(int(b) for b in y), min(t for t in g if t > 0)


def main():
    cells = list(lower())
    counts = Counter(d for _, d, _, _ in cells)
    assert counts == {1: 30, 2: 6}
    top = max(dot(x, Y) for _, _, Y, _ in cells)
    A = [v for v in cells if dot(x, v[2]) == top]
    assert top == 11 and len(A) == 4
    basis = sorted(set.intersection(*(set(i) for i, _, _, _ in A)))
    assert basis == [0, 5, 11, 15]
    assert [sum(U[i][j] for i in basis) for j in range(6)] == [2 * b for b in x]
    det = abs(int(fmpz_mat([U[i][:4] for i in basis]).det()))
    vertices = [(Y[4], Y[5]) for i, d, Y, _ in A]
    quadrangle = [vertices[i] for i in (0, 2, 3, 1)]
    area2 = sum(
        a * d - b * c
        for (a, b), (c, d) in zip(quadrangle, quadrangle[1:] + quadrangle[:1])
    )
    for k in range(4):
        (a, b), (c, d), (e, f) = (quadrangle[(k + l) % 4] for l in range(3))
        assert ((c - a) * (f - b) - (d - b) * (e - a)) * area2 > 0
    volume = Q(abs(area2), 8 * det)
    assert volume == Q(27, 16)
    # Scale z=t^2. Gamma Laurent coefficients through log degree two.
    contributions = []
    for I, d, Y, _ in A:
        M = fmpz_mat([U[i] for i in I]).transpose()
        L = solve(M, x)
        delta = (0, 1, 2, 3, 5, 7)
        h = solve(M, delta)
        z = [a for a, l in zip(h, L) if not l]
        u = [a for a, l in zip(h, L) if l]
        p = Q(1, d * z[0] * z[1])
        a, b = -2 * sum(u), -dot(Y, delta)
        c = dot(u, u) / 4 + dot(z, z) / 12
        contributions.append(
            [p * t for t in (1, a, b, c, a * a / 2, a * b, Q(b * b, 2))]
        )
    coeff = list(map(sum, zip(*contributions)))
    assert coeff == [0, 0, 0, Q(1, 4), 8, -15, 4 * volume]
    assert all(g > 2 for _, _, _, g in A)
    other = [v for v in cells if top - 2 <= dot(x, v[2]) < top]
    assert len(other) == 1
    I, d, Y, g = other[0]
    assert d == 2 and dot(x, Y) == 9
    assert (
        sorted(solve(fmpz_mat([U[i] for i in I]).transpose(), x))
        == [Q(-1, 2)] + [Q(1, 2)] * 5
    )
    return dict(
        simplex_count=counts,
        normalized_volume=sum(k * n for k, n in counts.items()),
        twice_height=top,
        basis=basis,
        twice_vertices=quadrangle,
        volume_ratio=str(volume),
        Laurent_terms=[list(map(str, v)) for v in contributions],
        sum=list(map(str, coeff)),
        first_correction=I,
        second_order_pi_cubed=-1,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
