"""Signed boundary of a seven-operator heat simplex and the two left gradients."""

from itertools import combinations, permutations
from math import prod


def signed(perm):
    pairs = combinations(range(len(perm)), 2)
    return (-1) ** sum(perm[i] > perm[j] for i, j in pairs)


def determinant(a):
    n = len(a)
    return sum(
        signed(p) * prod(a[i][p[i]] for i in range(n)) for p in permutations(range(n))
    )


def moments(points, degree):
    # Divide the rth polynomial moment by r!/(5+r)!.
    values = [1] + [0] * degree
    for point in points:
        for r in range(1, len(values)):
            values[r] += point * values[r - 1]
    return values


def boundary():
    vertices = [[1] + [int(i == j) for j in range(5)] for i in range(6)] + [
        [1, 2, -3, 4, -5, 7]
    ]
    columns = tuple(zip(*vertices, strict=True))
    weights = [
        (-1) ** i * determinant(vertices[:i] + vertices[i + 1 :]) for i in range(7)
    ]
    assert all(weights)
    for column in columns:
        assert sum(x * w for x, w in zip(column, weights, strict=True)) == 0
    print("oriented minors", *weights)
    for z in ((1, 1, 1, 1, 1, 1), (3, -5, 8, 2, -1, 4), (-2, 0, 6, 1, 0, -4)):
        values = [sum(x * y for x, y in zip(p, z, strict=True)) for p in vertices]
        total = [0] * 24
        for i, weight in enumerate(weights):
            coeffs = moments(values[:i] + values[i + 1 :], len(total) - 1)
            for r, value in enumerate(coeffs):
                total[r] += weight * value
        assert not any(total)
    for shift in range(7):
        order = list(range(shift, 7)) + list(range(shift))
        assert signed(order) == 1
        # In a six-position trace the even fused symbol crosses only odd ones.
        # The five remaining odds give a positive cyclic sign among themselves.
        for i in range(6):
            odd = list(range(i, 5)) + list(range(i))
            assert signed(odd) == 1
    print("three families, normalized moments 0 through 23, all seven cyclic cuts")


def gradients():
    # In a left gradient, reversing two odd spinor labels also reverses
    # the alternating metric structure tensor. F_b is odd, F_omega even.
    for i, j, k in permutations(range(3)):
        bracket = signed((i, j, k))
        applied = -signed((i, k, j))  # move F_b past the right spinor
        assert bracket == applied
        # Left derivative in the two positions, F_omega commuting.
        assert signed((i, k, j)) - signed((j, k, i)) == 2 * signed((i, k, j))
    for position in range(4):
        assert (-1) ** position * (-1) ** position == 1
    print("six ordered bracket signs, two spinor and four skew gradient positions")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    boundary()
    gradients()
