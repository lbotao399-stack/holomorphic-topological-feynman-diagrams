"""Tests for the rooted tree selection rule and full three-variable tags."""

from functools import cache
from itertools import product, combinations
from math import comb
import json

from tachyon import add, comm, det, exponential, mul, transfer


# Mixed runs start on A (0) or D (1). S goes from D to A.
@cache
def shapes(start, leaves):
    if leaves == 1:
        return 1, 1
    total = allowed = 0
    for cut in range(1, leaves):
        x, a = shapes(start, cut)
        y, b = shapes((start + cut) % 2, leaves - cut)
        total += x * y
        allowed += a * b
    assert total == comb(2 * leaves - 2, leaves - 1) // leaves
    vertices = [(start + i) % 2 for i in range(leaves + 1)]
    # Even counting *both* end runs as available, if at most two
    # labels can occur we have one unoccupied normal after rotation.
    if vertices.count(0) <= 2:
        nS = vertices[:-1].count(1)
        if nS > start:
            allowed = 0
    return total, allowed


def tree_check():
    rows = []
    for n in range(1, 33):
        a, d = (shapes(i, n) for i in (0, 1))
        assert a[0] == d[0]
        assert a[1] == int(n == 1) and d[1] == int(n < 3)
        rows.append([n, a[0], a[1], d[1]])
    return rows


def characters(weights):
    W = sum(weights)
    mon = [
        p
        for p in product(*(range(1 + (W - 1) // w) for w in weights))
        if sum(a * w for a, w in zip(p, weights)) < W
    ]
    # Compute every possible sum of t monomials through t=6.
    states = {(0, 0, 0)}
    counts = []
    for t in range(1, 7):
        states = {tuple(x + y for x, y in zip(a, b)) for a in states for b in mon}
        # Strongest loop possibility is r=t and one loop.
        assert not any(min(a) >= t for a in states)
        counts.append(len(states))
    return dict(weights=weights, monomials=len(mon), sums=counts)


def vertices(dim, inequalities):
    """Extreme points in sum(x)=1. The inequalities are a.x >= 0."""
    units = [tuple(int(i == j) for i in range(dim)) for j in range(dim)]
    rays = units + inequalities
    for active in combinations(rays, dim - 1):
        if dim == 1:
            t = (1,)
        elif dim == 2:
            (a,) = active
            t = (a[1], -a[0])
        elif dim == 3:
            a, b = active
            t = tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))
        if sum(t) < 0:
            t = tuple(-x for x in t)
        if sum(t) and all(sum(x * y for x, y in zip(row, t)) >= 0 for row in rays):
            yield t


def supports():
    # All one-, two- and three-term supports through total degree four.
    mon = [m for m in product(range(5), repeat=3) if sum(m) <= 4]
    result = []
    for size in (1, 2, 3):
        count = [0, 0]
        for terms in combinations(mon, size):
            A = [tuple(1 - x for x in m) for m in terms]
            pts = list(vertices(3, A))
            u = tuple(sum(x) for x in zip(*pts))
            strict = (
                bool(pts)
                and min(u) > 0
                and all(sum(x * y for x, y in zip(row, u)) > 0 for row in A)
            )
            B = [tuple(-v for v in col) for col in zip(*A)]
            certificate = next(vertices(size, B), None)
            assert strict != bool(certificate)
            count[int(strict)] += 1
        result.append(dict(size=size, possible=count[0], excluded=count[1]))
    return result


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def word_matrix(G, a):
    n = len(G[0])
    result = [[0] * n for _ in range(n)]
    for w, v in transfer(a).items():
        b = identity(n)
        for i in w:
            b = mul(b, G[i])
        result = add(result, b, v)
    return result


def examples():
    G = [
        [[1, 1, 0], [0, -1, 0], [0, 0, 0]],
        [[0, 0, 0], [0, 1, 1], [0, 0, -1]],
        [[1, 0, 0], [0, 0, 0], [1, 0, -1]],
    ]
    assert all(
        any(any(row) for row in comm(G[i], G[j])) for i in range(3) for j in range(i)
    )
    tags = {
        (0, 0, 0): [[1, 2], [0, 1]],
        (1, 0, 0): [[0, 1], [1, 0]],
        (0, 1, 0): [[3, 1], [0, 2]],
        (0, 0, 1): [[0, 1], [0, 0]],
        (1, 0, 1): [[2, 0], [0, 1]],
        (0, 1, 1): [[1, 1], [-1, 0]],
        (1, 1, 0): [[2, 0], [1, 0]],
        (6, 0, 0): [[1, 2], [0, 1]],
        (0, 6, 0): [[0, 1], [1, 0]],
    }

    def assemble(monomials, ordered=False):
        value = [[0] * 6 for _ in range(6)]
        for a in monomials:
            if ordered:
                P = identity(3)
                for i in range(3):
                    for _ in range(a[i]):
                        P = mul(P, G[i])
                P = [[(-1) ** sum(a) * x for x in row] for row in P]
            else:
                P = word_matrix(G, a)
            coeff = tags[a]
            value = add(
                value,
                [
                    [coeff[j // 3][i // 3] * P[i % 3][j % 3] for j in range(6)]
                    for i in range(6)
                ],
            )
        return value

    out = []
    for weights in [(1, 1, 1), (1, 1, 5)]:
        mon = [a for a in tags if sum(v * w for v, w in zip(a, weights)) < sum(weights)]
        M = assemble(mon)
        value = det(M)
        control = det(assemble(mon, True))
        assert value == exponential(M) and value and value != control
        out.append(
            dict(
                weights=weights,
                mass=[[str(v) for v in r] for r in M],
                determinant=str(value),
                ordered_control=str(control),
            )
        )
    return out


def polarization():
    # In each degree compare the sum of ordered words with the
    # commutative coefficients of a single noncommutative matrix power.
    G = [[[1, 2], [0, -1]], [[2, 0], [3, 1]], [[1, 0], [0, -2]]]
    current = {(0, 0, 0): identity(2)}
    counts = []
    for degree in range(10):
        nxt = {}
        for p, A in current.items():
            for i in range(3):
                b = list(p)
                b[i] += 1
                key = tuple(b)
                nxt[key] = add(nxt.get(key, [[0, 0], [0, 0]]), mul(A, G[i]), -1)
        current = nxt
        for (a, b, c), P in current.items():
            d = comb(a + b + c, a) * comb(b + c, b)
            assert P == [[d * t for t in row] for row in word_matrix(G, (a, b, c))]
        counts.append(len(current))
    assert sum(counts) == 285
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(
        json.dumps(
            dict(
                trees=tree_check(),
                supports=supports(),
                degrees=polarization(),
                examples=examples(),
                characters=[
                    characters(w) for w in ((1, 1, 1), (1, 1, 5), (2, 3, 5), (3, 4, 6))
                ],
            ),
            indent=2,
        )
    )
