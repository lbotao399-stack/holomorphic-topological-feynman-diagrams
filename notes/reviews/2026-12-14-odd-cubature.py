"""Raw segment determinants, with uneliminated orientation and degree-seven integration."""

from itertools import permutations, product
from pathlib import Path
from math import factorial, prod
from functools import cache
from flint import fmpz_mat as Z, fmpq as Q
import json

edges = range(6)
axes = range(5)


def simplex(n, k):
    if k == 1:
        yield (n,)
        return
    for j in range(n + 1):
        for tail in simplex(n - j, k - 1):
            yield (j, *tail)


nodes = [
    (
        T,
        12 - 2 * i,
        (-1) ** i * (12 - 2 * i) * factorial(12) // (factorial(i) * factorial(12 - i)),
    )
    for i in range(4)
    for b in simplex(3 - i, 6)
    for T in [tuple(2 * x + 1 for x in b)]
]
normal = 64 * factorial(12)


def verify_nodes():
    for w in simplex(7, 6):
        a = sum(Q(z, D) * prod(t**r for t, r in zip(T, w)) for T, D, z in nodes)
        assert a == 64 * prod(map(factorial, w))


def compress(left, right, flags, order):
    A = [(0, i) for i in left] + [(6, i) for i in right]
    E = [(order.index(k) + 1, j) for k, letters in enumerate(flags) for j in letters]
    intervals = []
    for i in axes:
        fixed = [
            j for j in range(7) if (j, i) in E or (j in (0, 6) and (j, i) not in A)
        ]
        if not fixed:
            return None
        intervals.extend((i, j, k) for j, k in zip(fixed, fixed[1:]))
    assert len(intervals) == 6
    # Calibrate the signed volume of the quotient by assigning one
    # independent auxiliary generator at the start of every interval.
    slots = A + list(product(range(1, 6), axes))
    rows = [
        [int(a == i and b == e) for a, b, c in intervals]
        + [int(k == i) * ((j == e) - (j == e + 1)) for j, k in slots]
        for e in edges
        for i in axes
    ]
    rows.extend([0] * 6 + [int(x == y) for y in slots] for x in E)
    sign = int(Z(rows).det())
    assert abs(sign) == 1
    return sign, intervals


def evaluate(p, data):
    sign, intervals = data
    D = int(Z(p).det())
    h = [[sum(x[i] for x in p[:j]) for i in axes] for j in edges]
    val = 0
    for t, d, z in nodes:
        means = [sum(w * x for w, x in zip(t, col)) for col in zip(*h)]
        row = [
            [d * h[e][i] - means[i] if a <= e < b else 0 for e in edges]
            for i, a, b in intervals
        ]
        val += z * int(Z(row).det())
    return -D * sign * val


def angular(A, B, flags):
    empty = [i for i in (0, 1) if 1 - i not in flags[i]]
    flags = flags + [[0, 1]]
    total = 0
    hist = {}
    for order in permutations(axes):
        reduced = compress(A, B, flags, order)
        if reduced is None:
            continue
        for hs in product(range(2), repeat=len(empty)):
            p = [[int(i == j) for j in axes] for i in range(4)]
            for i, t in zip(empty, hs):
                p[i][-1] = t
            p.append([0, 0, -1, -1, -1 - sum(hs)])
            assert all(not p[i][j] for i, z in enumerate(flags) for j in z)
            term = evaluate([p[i] for i in order], reduced)
            total += (-1) ** hs.count(0) * term
            hist[bool(term)] = hist.get(bool(term), 0) + 1
    return Q(total, 2 * normal), hist


def main():
    path = (
        Path(__file__).resolve().parents[2]
        / "explore/twisted-holography-N4/symmetry/ends.json"
    )
    verify_nodes()
    data = []
    for row in json.loads(path.read_bytes()):
        a, b = row["left"], row["right"]
        v, h = angular(a, b, row["fields"])
        assert v and str(v) == row["half"], (v, row)
        data.append(
            dict(
                ranks=[len(a), len(b)],
                nonzero=h[True],
                calls=len(nodes) * sum(h.values()),
                half=str(v),
            )
        )
    return dict(nodes=len(nodes), moments=len(list(simplex(7, 6))), integrals=data)


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
