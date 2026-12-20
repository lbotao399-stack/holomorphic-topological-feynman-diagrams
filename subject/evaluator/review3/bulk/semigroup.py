"""Independent normal-semigroup dimensions and theta operator. No htk imports."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from controls import converges, loops, theta

THETA = [(0, 1), (1, 3), (0, 2), (2, 3), (0, 3)]


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            lead = min(row)
            scale = row[lead]
            if lead not in pivots:
                pivots[lead] = {j: F(v) / scale for j, v in row.items()}
                break
            for j, v in pivots[lead].items():
                new = row.get(j, 0) - scale * v
                if new:
                    row[j] = new
                else:
                    row.pop(j, None)
    return len(pivots)


def quotient(edges, shift, expected_volume):
    size = len(edges)
    support = [
        tuple(int(j not in tree) for j in range(size))
        for tree in combinations(range(size), size - loops(edges, range(size)))
        if not loops(edges, tree)
    ]
    coeffs = [2, 3, 5, 7, 11, 13, 17, 19][: len(support)]
    sizes, dims, previous = [], [], []
    for k in range(size + 2):
        q = k + shift
        points = [
            x
            for x in product(range(1, (int(2 * q) + 1) // 2), repeat=size)
            if converges(edges, q, x)
        ]
        index = {x: j for j, x in enumerate(points)}
        rows = []
        for x in previous:
            positions = [
                index[tuple(i + j for i, j in zip(x, v, strict=True))] for v in support
            ]
            for i in range(size):
                row = {
                    j: c
                    for j, c, v in zip(positions, coeffs, support, strict=True)
                    if not i or v[i - 1]
                }
                rows.append(row)
        sizes.append(len(points))
        dims.append(len(points) - rank(rows))
        assert dims[-1] == sum(
            (-1) ** j * comb(size, j) * sizes[k - j] for j in range(min(size, k) + 1)
        )
        previous = points
    assert not dims[-1] and sum(dims) == expected_volume
    print(
        "edges",
        size,
        "shift",
        shift,
        "interiors",
        sizes,
        "quotient",
        dims,
        "volume",
        sum(dims),
    )


def operator():
    # [s^k]J(s) / pi from direct chain integrals. Test the operator at separable
    # and repeated nodes, including a zero derivative and the zero kernel.
    for source, left, right in [(2, 3, -1), (0, 2, -2), (-1, 1, 1), (4, 0, 2)]:
        lam = [[F(x)] for x in (source, left, right)]
        nodes = [source, source + left, source + right, source + left + right]
        elem = [sum(prod(row) for row in combinations(nodes, j)) for j in range(5)]
        data = []
        for k in range(13):
            coefficient = theta(lam, [(4, 0)] * k)
            v = (
                (-1) ** k
                * prod(F(5, 2) + j for j in range(k))
                * coefficient
                / factorial(k)
            )
            data.append(v)
            total = F(0)
            for j in range(min(k, 4) + 1):
                total += (
                    elem[j]
                    * prod(F(2 * k + 1, 2) - i for i in range(j))
                    * prod(k + 2 - i for i in range(j, 4))
                    * data[k - j]
                )
            assert total == 0
        print("theta", nodes, "J0/pi", data[0], "J1/pi", data[1], "orders 0..12")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for shift in [F(0), F(1, 2)]:
        quotient([(0, 1)] * 3, shift, 1)
        quotient(THETA, shift, 5)
    operator()
    print("PASS")
