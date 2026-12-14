"""Exact gradient minors and both maps of the fusion complex on 7,8,9 slots."""

from itertools import combinations, combinations_with_replacement
from math import comb, prod
from flint import fmpq_mat as Matrix
import json

POINTS = [
    [(i,) for i in range(-3, 4)],
    [(-1, 0), (-1, 1), (0, -1), (0, 0), (1, 0), (1, 1), (2, 1), (2, 2)],
    [
        (-1, -1, 1),
        (-1, 0, 0),
        (-1, 1, 0),
        (0, -1, 1),
        (0, 1, -1),
        (0, 1, 1),
        (1, -1, -1),
        (1, -1, 0),
        (1, 1, 0),
    ],
]


def rows(a):
    return list(combinations(range(a), 2))


def pivots(m):
    a, d = m.rref()
    return a, [next(j for j in range(m.ncols()) if a[i, j]) for i in range(d)]


def gradient(p):
    d = len(p[0])
    powers = [
        a for j in range(1, 5) for a in combinations_with_replacement(range(d), j)
    ]
    mat = Matrix(
        [
            [
                sum(
                    prod(point[t] for i, t in enumerate(a) if i != j)
                    for j, h in enumerate(a)
                    if h == u
                )
                for point in p
                for u in range(d)
            ]
            for a in powers
        ]
    )
    _, I = pivots(mat.transpose())
    _, J = pivots(mat)
    det = Matrix([[mat[i, j] for j in J] for i in I]).det()
    assert det and len(I) == len(J) == min(mat.nrows(), mat.ncols())
    return dict(
        rows=mat.nrows(),
        cols=mat.ncols(),
        rank=len(I),
        row_indices=I,
        column_indices=J,
        minor=str(det),
    )


def edge_quotient(points):
    """Use the row sums and polarized quadratic relations as the presentation."""
    n = len(points)
    pairs = rows(n)
    relations = [[int(i in e) for e in pairs] for i in range(n)]
    for a, b in combinations_with_replacement(range(len(points[0])), 2):
        relations.append(
            [
                points[i][a] * points[j][b] + points[i][b] * points[j][a]
                for i, j in pairs
            ]
        )
    reduced, pivot = pivots(Matrix(relations))
    free = [k for k in range(len(pairs)) if k not in pivot]
    assert len(free) == 4 * n - 15
    result = Matrix(len(free), len(pairs))
    for i, k in enumerate(free):
        result[i, k] = 1
        for j, h in enumerate(pivot):
            result[i, h] = -reduced[j, k]
    assert (result * Matrix(relations).transpose()).rank() == 0
    return result, free


def fused(p, i, j):
    # Restrict the nonconstant coordinates to z_i=z_j, and omit row j.
    h = next(k for k, (a, b) in enumerate(zip(p[i], p[j])) if a != b)
    return [
        tuple(
            x * (p[i][h] - p[j][h]) - v[h] * (p[i][k] - p[j][k])
            for k, x in enumerate(v)
            if k != h
        )
        for t, v in enumerate(p)
        if t != j
    ]


def verify(p):
    n = len(p)
    d = n - 6
    assert len(set(p)) == n
    assert all(
        Matrix([[1, *x] for x in s]).rank() == d + 1 for s in combinations(p, n - 3)
    )
    g = gradient(p)
    forms, _ = edge_quotient(p)
    edge = rows(n)
    local = 4 * n - 19
    r = len(edge) * local
    partitions = {}
    D = Matrix(r, comb(n, 3) + 3 * comb(n, 4))
    J = Matrix(comb(forms.nrows(), 2), r)
    pairs = rows(n - 1)
    for f, (i, j) in enumerate(edge):
        block, free = edge_quotient(fused(p, i, j))
        groups = [(t,) if t != i else (i, j) for t in range(n) if t != j]
        for k, (a, b) in enumerate(pairs):
            ptn = tuple(
                sorted(
                    [g for v, g in enumerate(groups) if v not in (a, b)]
                    + [tuple(sorted(groups[a] + groups[b]))]
                )
            )
            idx = partitions.setdefault(ptn, len(partitions))
            for h in range(local):
                D[local * f + h, idx] = block[h, k]
        for h, k in enumerate(free):
            a, b = pairs[k]
            merge = [
                edge.index(tuple(sorted((u, v)))) for u in groups[a] for v in groups[b]
            ]
            x = [sum(forms[t, i] for i in merge) for t in range(forms.nrows())]
            for row, (u, v) in enumerate(rows(forms.nrows())):
                J[row, local * f + h] = forms[u, f] * x[v] - forms[v, f] * x[u]
    assert len(partitions) == D.ncols()
    assert (J * D).rank() == 0
    a, b = D.rank(), J.rank()
    assert b == J.nrows() - 10
    assert r - a - b == d * n - g["rank"] == {7: 3, 8: 2, 9: 0}[n]
    return dict(
        waves=n,
        points=p,
        gradient=g,
        scalar_columns=D.ncols(),
        dimension=r,
        trace_rank=a,
        exterior_rank=b,
        unlifted=r - a - b,
        kernel=D.ncols() - a,
    )


if __name__ == "__main__":
    print(json.dumps(list(map(verify, POINTS)), indent=2))
