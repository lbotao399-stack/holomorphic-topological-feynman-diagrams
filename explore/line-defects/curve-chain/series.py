"""Signed sharp tests for every bracketing through six leaves."""

from functools import cache
from math import factorial, comb, prod
from itertools import combinations
import json

from flint import fmpq as Q, fmpq_mat as Mat
from all_graphs import laplacian


def beta(a, b):
    return Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def parity(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


@cache
def trees(size):
    if size == 1:
        return ((),)
    return tuple(
        (a, b) for j in range(1, size) for a in trees(j) for b in trees(size - j)
    )


@cache
def length(T):
    return 1 if not T else sum(map(length, T))


def full(H, T, K, example=False):
    # Build the normal-axis choices and resistance section by the tree,
    # then compare the entire graph with the predicted density.
    E = length(T)
    p = -E % H
    q = (E + p) // H
    n = E - q
    axes = tuple(range(1, p + 1))
    assert len(axes) == p
    starts = []

    def visit(t, axis, a, b, index, new, c):
        if not t:
            starts.append((a, b, 1 / c))
            assert axis == tuple(range(1, H))
            return (-1) ** K[index], Q(1), 1 / c**2
        left, right = t
        i, j = length(left), length(right)
        p1, p2 = -i % H, -j % H
        q1, q2 = (i + p1) // H, (j + p2) // H
        u = Q(1 + index + j, 4 + index + j + i)
        v = 1 - u
        sign = (-1) ** (p1 * H * (j - q2))
        if p1 + p2 < H:
            if example:
                assert p1 == p2 == 1
                axis = axis[::-1]
                sign *= -1
            first, second = axis[:p1], axis[p1:]
            h1 = p1 + q1 + sum(K[index : index + i])
            h2 = p2 + q2 + sum(K[index + i : index + i + j])
            powers = (h1 - 1, h2 - 1)
            jac = c
            b1, a2 = b, a
            c1, c2 = u * c, v * c
        else:
            allowed = [z for z in range(1, H) if z not in axis]
            k = allowed.pop(-1 if example else 0)
            first = tuple(sorted([*axis, k, *allowed[: p1 - len(axis) - 1]]))
            second = tuple(sorted([*axis, k, *allowed[p1 - len(axis) - 1 :]]))
            inner = tuple(i for i in second if i not in axis)
            # dX^0 from the first piece. Factor -1 from differentiation.
            sign *= (
                -((-1) ** len(inner))
                * parity(inner + axis)
                * parity(tuple(0 if s == k else s for s in first) + inner)
            )
            powers = (H - 1 - p1, H - 1 - p2)
            jac = c / u**2 / v**2
            b1 = a2 = new + i - q1 + j - q2
            normal[b1] = k
            c1, c2 = c / u, c / v
        s1, r1, j1 = visit(left, first, a, b1, index, new, c1)
        s2, r2, j2 = visit(right, second, a2, b, index + i, new + i - q1, c2)
        f, g = powers
        return sign * s1 * s2 * u**f * v**g, r1 * r2 * beta(f + 1, g + 1), j1 * j2 * jac

    normal = [0] * n
    expected, integral, jac = visit(T, axes, n, n + 1, 0, 0, Q(1))
    assert min(normal) > 0
    if example:
        assert normal == ([1, 2, 2] if p else [1, 2, 1, 2])
    edges = [(a, b) for a, b, _ in starts]
    t = [z for _, _, z in starts]
    U0, U, I, J, _ = laplacian(n, edges, t)
    assert U == U0 and min(I) > 0

    def evaluate(mask):
        M = []
        for e, (a, b) in enumerate(edges):
            for u in range(H):
                z = (
                    I[e]
                    if u == 0
                    else sum(
                        J[e][i]
                        for i, r in enumerate(normal)
                        if u == r and mask >> i & 1
                    )
                )
                row = [0] * (E + n * H + p)
                row[e] = z
                if a < n:
                    row[E + H * a + u] = -1
                if b < n:
                    row[E + H * b + u] = 1
                elif u in axes:
                    row[E + H * n + axes.index(u)] = 1
                M.append(row)
        return Mat(M).det()

    coeff = sum(
        (-1) ** (n - mask.bit_count()) * evaluate(mask) for mask in range(1 << n)
    )
    coeff *= (-1) ** ((H - 1) * E * (E - 1) // 2) * prod(
        (-z) ** k for z, k in zip(I, K)
    )
    density = coeff * jac / U**H
    assert density == expected, (H, T, normal, density, expected)
    return (1 if expected > 0 else -1) * integral * factorial(q + sum(K) + p - 1)


def verify():
    totals = {}
    for H in range(2, 6):
        count = 0
        for E in range(2, 7):
            assert len(trees(E)) == comb(2 * E - 2, E - 1) // E
            for r, T in enumerate(trees(E)):
                for K in [[0] * E, [(i * i + r + H) % 3 for i in range(E)]]:
                    full(H, T, K)
                    count += 1
        totals[H] = count
    path = ((), ())
    incoming = ((), (path, path))
    both = (incoming, ())
    values = []
    for k in range(17):
        K = [0, k, 0, 0, 0]
        curvature = full(3, incoming, K, True)
        straight = full(3, both, K + [0], True)
        assert curvature == Q((-1) ** (k + 1) * factorial(k + 1), k + 3)
        assert straight == curvature / (2 * (k + 2))
        values.append([str(straight), str(curvature)])
    return dict(bracketings_and_profiles=totals, square_pairs=values)


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True, indent=2))
