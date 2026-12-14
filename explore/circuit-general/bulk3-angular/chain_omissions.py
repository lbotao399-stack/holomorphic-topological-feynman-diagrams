"""Verify the signed chain law on grounded resistance charts using exact rational derivatives."""

from hashlib import sha256
from itertools import product
from math import prod
import json
from flint import fmpq as Q, fmpq_mat as Matrix


def paths(lengths):
    # Parallel paths between 0 and 1, with disjoint internal vertices.
    edges, chords = [], []
    v = 2
    for k, length in enumerate(lengths):
        nodes = [0] + list(range(v, v + length - 1)) + [1]
        if k != len(lengths) - 1:
            chords.append(len(edges))
        edges.extend(zip(nodes, nodes[1:]))
        v += length - 1
    return v, edges, chords


def density(edges, chords, src, t):
    # Last vertex grounded and last resistance fixed.
    incidence = Matrix(
        [[int(i == u) - int(i == v) for i in range(len(src) - 1)] for u, v in edges]
    )
    weighted = Matrix(
        [[b / tj for b in row] for tj, row in zip(t, incidence.tolist(), strict=True)]
    )
    lap = incidence.transpose() * weighted
    transfer = weighted * lap.inv()
    flows = transfer * Matrix(src[:-1])
    response = transfer * incidence.transpose()
    jac = Matrix(
        [
            [
                (response[i, j] - int(i == j)) * flows[j, a] / t[j]
                for j in range(len(edges) - 1)
            ]
            for i in chords
            for a in range(len(src[0]))
        ]
    )
    return jac.det() * (prod(t) * lap.det()) ** (len(chords) + len(src[0]))


def check(n, H, ell, p, twice=False):
    lengths = [ell, H + 1 - ell] + [H] * (n - 1)
    v, edges, chords = paths(lengths)
    assert len(edges) == n * H + 1 and len(chords) == n
    src = [
        [0]
        + [
            ((k + 2) ** 3 * (j + 1) ** 2 + 7 * k * j + 3 * k * k + 11 * j) % 67 - 33
            for j in range(1, H)
        ]
        for k in range(v)
    ]
    for a in range(1, H):
        src[-1][a] = -sum(r[a] for r in src[:-1])
    if twice:
        assert ell >= 2 and n >= 2
        for row in src:
            row[1] = 0
    for j, (s, (a, b)) in enumerate(zip(p, edges)):
        src[a][0] += s
        src[b][0] -= s
        if twice and j == 1:
            src[a][1] += 1
            src[b][1] -= 1
    assert all(sum(r[a] for r in src) == 0 for a in range(H))
    exterior = [Q(j + 3, j + 1) for j in range(len(edges) - ell)]
    ref = None
    signs = []
    for point in product((1, 3), repeat=ell):
        linear = sum(a * b for a, b in zip(p, point, strict=True))
        jac = density(edges, chords, src, [Q(a) for a in point] + exterior)
        factor = linear ** (n - 1)
        if twice:
            assert jac == 0
        elif factor and ref is None:
            ref = jac / factor
        elif ref is None:
            assert jac == 0
        else:
            assert jac == ref * factor
        signs.append(int(jac > 0) - int(jac < 0))
    if not twice:
        assert ref, (n, H, ell, p)
    return dict(
        loops=n,
        dimension=H,
        path=lengths,
        first=p,
        double=twice,
        density_hash=sha256(str(ref).encode()).hexdigest() if ref else None,
        counts=[signs.count(i) for i in (-1, 0, 1)],
    )


if __name__ == "__main__":
    tests = []
    for n, H in ((1, 3), (2, 3), (2, 4), (3, 3), (4, 4), (5, 3)):
        for ell in range(1, H + 1):
            tests.append(check(n, H, ell, [int(j == ell // 2) for j in range(ell)]))
            if ell >= 3:
                tests.append(check(n, H, ell, [2 * (-1) ** j + j for j in range(ell)]))
            if ell >= 2:
                tests.append(check(n, H, ell, [1, -1] + [0] * (ell - 2)))
                if n > 1:
                    tests.append(check(n, H, ell, [1] + [0] * (ell - 1), True))
    print(json.dumps(tests, indent=1))
