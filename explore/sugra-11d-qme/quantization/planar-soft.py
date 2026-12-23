"""Check the moment system and the two tested coefficient relations."""

from itertools import combinations, product


def alternating(n, l):
    indices = range(3, n + 1)
    basis = [t for t in combinations(indices, 3) if sum(t) == n]
    pivots = {}
    p = 1009
    for r in range(1, l + 1):
        for i, j in combinations(indices, 2):
            k = n - r - i - j
            if k <= j:
                continue
            source = (i, j, k)
            row = {}
            for m, value in enumerate(source):
                out = list(source)
                out[m] += r
                index = tuple(sorted(out))
                if len(set(index)) != 3:
                    continue
                row[index] = value * (-1) ** (index.index(value + r) - m)
            while row:
                key = max(row)
                if not row[key] % p:
                    del row[key]
                    continue
                if key not in pivots:
                    scale = pow(row[key], -1, p)
                    pivots[key] = {a: scale * b % p for a, b in row.items() if b % p}
                    break
                lead = row[key]
                for a, b in pivots[key].items():
                    row[a] = (row.get(a, 0) - lead * b) % p
    return len(basis), len(pivots)


def _add(p, q):
    return p[0] + q[0], p[1] + q[1]


def _det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def _symbol(*vs):
    # Alternating, invariant, homogeneous and nonzero on the triple locus.
    def line(p):
        return [sum(_det(p, q) ** j for q in vs) for j in (4, 6, 8, 9, 10)]

    def determinant(a):
        if len(a) == 1:
            return a[0][0]
        return sum(
            (-1) ** i
            * col
            * determinant([s[:i] + s[i + 1 :] for s in a[1:]])
            for i, col in enumerate(a[0])
        )

    # Degree 37 makes the triple restriction potentially nonzero.
    return determinant([line(p) for p in vs])


def _g(a, b, x, t):
    return _symbol((a, 0), (b, 0), (t, x), (0, 1), (-a - b - t, -x - 1))


def _cyclic(a, b, c, x, t):
    return c * (x * (_g(a, b, x, t + c) - _g(a, b, x, t))
                + _g(a, b, x, t - c * x) - _g(a, b, x, t))


def _cross(a, b, c, x, t):
    vs = [(a, 0), (b, 0), (c, 0), (t, x), (0, 1), (-a - b - c - t, -x - 1)]
    return sum(
        (-1) ** (i + j) * _det(vs[i], vs[j])
        * _symbol(_add(vs[i], vs[j]), *(v for k, v in enumerate(vs) if k not in (i, j)))
        for i, j in product(range(3), range(3, 6))
    )


if __name__ == "__main__":
    total = 0
    for d in range(13, 82, 2):
        size, rank = alternating(d, 2)
        assert size == rank, (d, size, rank)
        total += rank
    print("odd degrees 13 through 81, columns and pivots", total)
    assert alternating(12, 2) == (1, 0)
    assert _g(1, 2, 0, 3)
    tests = nonzero = 0
    for x, t in product((-3, 0, 2, 5), (1, 4, 9)):
        a, b, c = 1, 3, -2
        left = _cross(a, b, c, x, t)
        right = sum(_cyclic(*v, x, t) for v in ((a, b, c), (b, c, a), (c, a, b)))
        assert left == -right, (x, t, left, right)
        nonzero += bool(left)
        tests += 1
    print("cross fusions", tests, "nonzero", nonzero)
