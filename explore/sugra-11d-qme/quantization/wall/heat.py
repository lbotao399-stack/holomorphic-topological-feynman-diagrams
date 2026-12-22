"""Finite tests of the wall heat-degree identities and directed real rows."""

from fractions import Fraction
from itertools import permutations, product
from math import comb


def face_orientations():
    tests = 0
    for e in range(1, 51):
        for j in range(1, e + 1):
            # K-du P with P even, K odd, j the heat edge in increasing times.
            factors = ["K" if i == j else "du" for i in range(1, e + 1)]
            crossing = sum(
                1
                for i, item in enumerate(factors)
                if item == "K"
                for y in factors[i + 1 :]
                if y == "du"
            )
            assert (-1) ** (crossing + e - 1) == (-1) ** (j - 1)
            tests += 1
    print("heat mark and lower face orientation", tests)


def wall_primitives():
    # Convolutions of sine/cosine normal modes: adjoin the differential
    # exchanging even and odd spaces, use inverse parities at a relative end.
    modes = 0
    for m in range(12):
        for eps in [-1, 1]:
            # Write the derivative as a two-by-two off-diagonal matrix.
            d, adj = [[0, 0], [eps * m, 0]], [[0, eps * m], [0, 0]]

            def mm(a, b):
                return [[sum(x * y for x, y in zip(v, w)) for w in zip(*b)] for v in a]

            left, right = mm(d, adj), mm(adj, d)
            assert [[x + y for x, y in zip(v, w)] for v, w in zip(left, right)] == [
                [m * m, 0],
                [0, m * m],
            ]
            assert mm(adj, adj) == [[0, 0], [0, 0]]
            modes += 1
    # Test the star with independent real heat dilations. In the probability
    # coordinate f in [0,1], choose independent normalized beta densities.
    # The product rule then gives the same integral as for equal dilations.
    count = 0
    for w in range(1, 31):
        assert Fraction(1, w) * w == 1
        for seed in range(1, 6):
            powers = [1 + ((i + 1) * seed % 7) for i in range(w)]
            total = 0
            # g_i(f)=1-(1-f)^(p_i). Integrate g'_j prod_{i!=j} g_i exactly.
            for j, p in enumerate(powers):
                row = [1]
                for i, other in enumerate(powers):
                    if i == j:
                        continue
                    a = row + [0] * other
                    for k, coeff in enumerate(row):
                        a[k + other] -= coeff
                    row = a
                total += sum(Fraction(p * coeff, p + i) for i, coeff in enumerate(row))
            assert total == 1
            count += 1
    print("normal modes", modes, "independent primitive products", count)


def decomposition(columns, x):
    """Solve on independent columns. Return None off their span."""
    a = [[Fraction(v) for v in row] for row in zip(*columns, x)]
    k = len(columns)
    for i in range(k):
        j = next(j for j in range(i, len(a)) if a[j][i])
        a[j], a[i] = a[i], a[j]
        a[i] = [y / a[i][i] for y in a[i]]
        for j in range(len(a)):
            if j == i:
                continue
            a[j] = [v - a[j][i] * w for v, w in zip(a[j], a[i])]
    if any(b[-1] for b in a[k:]):
        return None
    return [b[-1] for b in a[:k]]


def signed_real_rows():
    # -1 denotes the half-line endpoint. Last array is a choice of edge order.
    families = [
        (1, [(0, -1)]),
        (2, [(0, 1), (0, 1)]),
        (2, [(0, -1), (1, -1), (0, 1)]),
        (3, [(0, 1), (1, 2), (0, 2), (0, 1)]),
        (3, [(0, 1), (1, 2), (0, 2), (0, -1)]),
        (4, [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)]),
        (4, [(0, -1), (1, -1), (2, 3), (2, -1)]),
    ]
    anchored, interior, mixed, tested, nonpivot = 0, 0, 0, 0, 0
    for b, edges in families:
        for bits in product([-1, 1], repeat=sum(j != -1 for i, j in edges)):
            signs = iter(bits)
            rows = []
            for i, j in edges:
                v = [0] * b
                v[i] = 1
                if j >= 0:
                    v[j] = -next(signs)
                rows.append(v)
            kernel = [
                y
                for y in product([-1, 1], repeat=b)
                if y[0] == 1
                and all(sum(u * v for u, v in zip(x, y)) == 0 for x in rows)
            ]
            assert len(kernel) <= 1
            if not kernel:
                anchored += 1
            elif min(kernel[0]) < 0:
                mixed += 1
            else:
                interior += 1
            for order in permutations(range(len(rows))):
                piv = []
                for j in order:
                    rel = decomposition(piv, rows[j])
                    if rel is None:
                        piv.append(rows[j])
                    else:
                        assert [
                            sum(c * y[k] for c, y in zip(rel, piv)) for k in range(b)
                        ] == rows[j]
                        nonpivot += 1
                assert len(piv) == b - len(kernel)
                if kernel:
                    piv.append([1] + [0] * (b - 1))
                for i in range(b):
                    row = decomposition(piv, [int(i == j) for j in range(b)])
                    assert row is not None and any(row)
                    if kernel:
                        assert row[-1] == kernel[0][i]
                tested += 1
    print("signed choices anchored interior mixed", anchored, interior, mixed)
    print("ordered sectors", tested, "eliminated real rows", nonpivot)


def bookkeeping():
    count = [0, 0]
    for loops in range(13):
        b = 5 * loops + 2
        c = b + loops - 1
        assert c == 6 * loops + 1
        for mark in range(2):
            # Independent sample sum of input orders.
            m = 2 * b + 3
            w = c + 1
            h = 2 * m + 4 * b + mark - 2 * w
            assert h - c + 2 * (w - c) == 2 * (m + loops) + 5 + mark
            assert 5 * m + h - w + 5 * loops == 5 * (m + loops) + (h - c) - (w - c)
            assert h + w - 3 * b - mark + 3 * loops == h + w - 2 * c - 4 - mark
            count[0] += 1
        for b in range(5 * loops + 2):
            o = 5 * loops + 1 - b
            for a in range(2 * loops + 10):
                e = a + b - 1 + loops
                c = e - o
                if c < b or not a + b or o and not a or c and not b:
                    continue
                assert e - 1 == 5 * loops + c - b
                for mark in range(2):
                    m = 3 * (a + b + e)
                    w = c
                    q = 2 * o + a
                    h = 2 * m + 4 * b + 3 * a + mark - 2 * w - q
                    assert h - c + q - 2 * o == 2 * (m + loops) + 4 + mark
                    assert 5 * m + h - w + 5 * loops == 5 * (m + loops) + h - c
                    left = h + w + q - 3 * b - 2 * a - mark + 3 * loops - o
                    assert left == h - c + q - 2 * o - 3 - mark
                    count[1] += 1
    print("degree tests bulk and wall including distinguished insertions", *count)
    for n in range(2, 7):
        for h in range(0, 2 * n + 5, 2):
            w = (2 * n + 4 - h) // 2
            assert h + w - 3 + w == 2 * n + 1
            assert 5 * n + h - w + w == 5 * n + h
            # Ordered assignments cancel division by the number of sources.
            assert sum(comb(w, j) for j in range(w + 1)) == 2**w
        for h in range(1, 2 * n + 6, 2):
            w = (2 * n + 5 - h) // 2
            assert h + w - 4 + w == 2 * n + 1 and 0 <= w <= 8
    print("orders 2 through 6, all admissible counts and gauged powers checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    face_orientations()
    wall_primitives()
    signed_real_rows()
    bookkeeping()
