"""Independent original grounded solves for the two simultaneous five-slot tests."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mat as Matrix

CG = Path(__file__).resolve().parents[2] / "explore/circuit-general"
catalog = json.loads((CG / "fiveloop/enum_d3.json").read_bytes())["bulk3"]
archive = json.loads((CG / "bulk3-angular/share-slots/slots.json").read_bytes())
unit = ((0, 0), (0, 1), (0, 2), (1, 1), (15, 0))
rotation = Matrix([[2, 2, 1], [-1, 2, -2], [-2, 1, 2]]) * Q(1, 3)
assert rotation.det() == 1 and rotation * rotation.transpose() == Matrix(
    [[int(i == j) for j in range(3)] for i in range(3)]
)


def samples(row):
    edges = list(map(tuple, row["edges"]))
    # Ground the source vertex 11. The first three sources lie at 8,9,10.
    incidence = Matrix(
        [[int(u == j) - int(v == j) for j in range(11)] for u, v in edges]
    )
    sources = Matrix([[int(v == j + 8) for j in range(3)] for v in range(11)])

    def solve(t):
        weighted = Matrix([[a / r for a in z] for z, r in zip(incidence.tolist(), t)])
        y = weighted * (incidence.transpose() * weighted).inv() * sources
        assert incidence.transpose() * y == sources
        return y

    base = list(range(1, 17))
    yield solve(base)

    def ends(v):
        return [e for e, edge in enumerate(edges) if v in edge]

    def core(mark, e):
        u = mark
        while u >= 8:
            u = sum(edges[e]) - u
            if u >= 8:
                (e,) = set(ends(u)) - {e}
        return u

    for v in range(8, 12):
        a, b = sorted(ends(v), key=lambda e: core(v, e))
        assert core(v, a) < core(v, b)
        t = base.copy()
        t[a] += Q(t[b], 2)
        t[b] = Q(t[b], 2)
        yield solve(t)


def directions(row):
    measurements = list(samples(row))
    r = [t * rotation.transpose() for t in measurements]
    fixed = Matrix([[v[e, j] for e, j in unit] for v in measurements]).det()
    mixed = Matrix(
        [[v[0, j] for j in range(3)] + [v[15, 0], v[15, 1]] for v in r]
    ).det()
    assert fixed and mixed
    return list(map(str, (fixed, mixed)))


def obstruction(pair, axes):
    a, b = pair
    if axes == (0, 1):
        if 14 not in pair:
            return 0
        if 15 not in pair:
            return 1
        return 2
    if 15 not in pair or a in (12, 13):
        return 0
    if a <= 10:
        return 1
    assert a in (11, 14)
    return 2


def replay():
    d = [directions(row) for row in catalog]
    assert len(d) == 410 and d == archive["determinants"]
    cases = [
        obstruction(pair, axes)
        for pair in combinations(range(16), 2)
        for axes in combinations(range(3), 2)
    ]
    assert len(cases) == 360
    g0, g1, g2 = (z["edges"] for z in catalog[:3])
    assert [g0[j] for j in (2, 14, 4, 12, 15, 13)] == [
        [0, 8],
        [8, 9],
        [1, 9],
        [6, 10],
        [10, 11],
        [7, 11],
    ]
    assert [g1[j] for j in (2, 15, 4, 11, 13, 12, 14)] == [
        [0, 8],
        [8, 9],
        [1, 9],
        [6, 10],
        [7, 10],
        [6, 11],
        [7, 11],
    ]
    assert [g2[j] for j in (1, 4, 2, 5, 11, 12, 13, 14, 15)] == [
        [0, 8],
        [1, 8],
        [0, 9],
        [1, 9],
        [5, 7],
        [6, 10],
        [6, 11],
        [7, 10],
        [7, 11],
    ]

    def digest(v):
        return sha256(json.dumps(v, separators=(",", ":")).encode("ascii")).hexdigest()

    return dict(
        solves=5 * len(d),
        signed_determinants=2 * len(d),
        digest=digest(d),
        cases=len(cases),
        exclusions=[cases.count(i) for i in range(3)],
        exclusions_sha256=digest(cases),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(replay(), indent=1))
