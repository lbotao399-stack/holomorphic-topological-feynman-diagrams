"""The signs and heat currents for parallel spin paths at orders two and three."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise
from math import prod


def det(a):
    rows = [list(map(F, row)) for row in a]
    value = 1
    for i in range(len(rows)):
        j = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if j is None:
            return 0
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            value *= -1
        row = rows[i]
        value *= row[i]
        for j in range(i + 1, len(rows)):
            if rows[j][i]:
                c = rows[j][i] / row[i]
                for k in range(i, len(rows)):
                    rows[j][k] -= c * row[k]
    return value


def parity(labels):
    return (-1) ** sum(y < x for i, x in enumerate(labels) for y in labels[i + 1 :])


def signs(core, cycles, lengths):
    root = max(max(x) for x in core)
    nv = root + 1
    edges, arm = [], []
    for i, ((a, b), n) in enumerate(zip(core, lengths, strict=True)):
        edges.extend(pairwise([a, *range(nv, nv + n - 1), b]))
        nv += n - 1
        arm.extend([i] * n)
    rows = [[(a == i) - (b == i) for a, b in edges] for i in range(nv) if i != root]
    loops = [[cycle[i] for i in arm] for cycle in cycles]
    gram = [[sum(x * y for x, y in zip(u, v)) for u in loops] for v in loops]
    phases = [i for i in range(len(core)) for _ in range(lengths[i] - 1)]
    sign = (-1) ** sum(len(core) - 1 - i for i in phases)
    incidence = det(rows + loops) / det(gram)
    assert abs(incidence) == 1
    flags = [(e, v) for e, ends in enumerate(edges) for v in ends]
    order = [(-1, v) for v in range(root + 1, nv)] + flags
    local = [x for v in range(nv) for x in order if x[1] == v]
    wick = parity([order.index(x) for x in local])
    return int(sign * incidence), wick


def currents(lengths):
    n = len(lengths)
    times = [
        [F(2 * j + 3 * i + 1, 67) for j in range(k)] for i, k in enumerate(lengths)
    ]
    R = list(map(sum, times))
    W = sum(1 / r for r in R)
    D = prod(R) * W
    s = [1 / r / W for r in R]
    C = [[(i == j) - (j == n - 1) for j in range(n)] for i in range(n - 1)]
    assert D == det(
        [[sum(x * y * r for x, y, r in zip(u, v, R)) for u in C] for v in C]
    )
    assert sum(R) * prod(R) ** (n - 2) / D ** (n - 1) == det(
        [[s[i] * u[i] - s[-1] * u[-1] for i in range(n - 1)] for u in C]
    )
    sigma = [[sum(t[j:]) / r for j in range(1, len(t))] for t, r in zip(times, R)]
    p = [
        [(-1) ** j * (3 * j + i + 1) for j in range(k - 1)]
        for i, k in enumerate(lengths)
    ]
    L = sum(x * y for xs, ys in zip(sigma, p) for x, y in zip(xs, ys))
    initial = []
    for i, t in enumerate(times):
        z = sigma[i]
        a = s[i] * L - sum(x * y for x, y in zip(z, p[i]))
        initial.append(a)
        y = [a]
        for j, x in enumerate(z):
            assert a == s[i] * L + sum(((v > x) - v) * p[i][k] for k, v in enumerate(z))
            a += p[i][j]
            y.append(a)
        assert sum(x * r for x, r in zip(y, t)) == L / W
        for j, v in enumerate(p[i]):
            assert R[i] * (y[j + 1] - y[j]) == R[i] * v
    assert not sum(initial)


def test(core, cycles):
    n = 5 * len(cycles) + 1
    result = Counter()
    possible = set()
    for cuts in combinations(range(1, n), len(core) - 1):
        lengths = tuple(b - a for a, b in pairwise((0, *cuts, n)))
        if len(core) == len(cycles) + 1:
            currents(lengths)
        if max(lengths) <= 5:
            possible.add(tuple(sorted(lengths)))
        result[signs(core, cycles, lengths)] += 1
    assert len(result) == 1
    print("core", core, "signs", sorted(result.items()))
    print("lengths up to five", sorted(possible))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    for n in (3, 4):
        test(
            [(0, 1)] * n,
            [[(i == j) - (j == n - 1) for j in range(n)] for i in range(n - 1)],
        )
    test(
        [(0, 2), (0, 2), (1, 2), (1, 2), (0, 1)],
        [[1, -1, 0, 0, 0], [0, 0, 1, -1, 0], [-1, 0, 1, 0, 1]],
    )
