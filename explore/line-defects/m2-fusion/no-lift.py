"""Trace on the pure zero-jet component of the cubic singlet on an M2 line."""

from fractions import Fraction as Q
from math import comb, perm

from flint import fmpq_mat as Mat


def partitions(n, cap):
    if n == 0:
        yield ()
    for d in range(min(n, cap), 0, -1):
        for tail in partitions(n - d, d):
            yield (d, *tail)


def trace(x):
    return sum(x[i, i] for i in range(x.nrows()))


def quadratic(partition):
    """The most general quadratic rotation shift, up to conjugacy."""
    n = sum(partition)
    a, b, c = (Mat(n, n) for _ in range(3))
    off = 0
    for size in partition:
        for j in range(size):
            i = j + off
            c[i, i] = 2 * j + 1 - size
            if j:
                a[i - 1, i] = 2 * j
            if j < size - 1:
                b[i + 1, i] = -2 * (size - 1 - j)
        off += size
    assert a * b - b * a == 4 * c
    assert c * a - a * c == -2 * a
    assert c * b - b * c == 2 * b
    assert trace(a * b) == -2 * trace(c * c)
    return a, b, c


def trace_test(n):
    units = []
    identity = Mat(n, n)
    for i in range(n):
        identity[i, i] = 1
        for j in range(n):
            e = Mat(n, n)
            e[i, j] = 1
            units.append((e, e.transpose()))

    # Defining trace on a product of two projected zero modes.
    def product(x, y):
        return trace((x - identity * (trace(x) / n)) * (y - identity * (trace(y) / n)))

    casimir = sum(product(e, f) for e, f in units)
    assert casimir == n * n - 1

    def a3(x, y):
        # Uncombined ordered terms of (A3) at n=1, factoring out epsilon_1.
        value = sum(
            product((x * y - y * x) * e, f) / 2
            + product(x * e, y * f)
            - product(x * y * e, f)
            for e, f in units
        )
        assert value == -n * trace(x * y)
        return value

    def pair(left, right):
        z, w = left
        u, v = right
        return a3(z, v) - a3(u, w)

    count = 0
    for partition in partitions(n, n):
        a, b, c = quadratic(partition)
        shifts = [(3 * a, 0 * a), (2 * c, a), (b, 2 * c), (0 * b, 3 * b)]

        result = (
            -3 * casimir + pair(shifts[0], shifts[3]) - 3 * pair(shifts[1], shifts[2])
        )
        assert result == -3 * (n * n - 1 - 12 * n * trace(c * c))
        assert result != 0
        if partition == (n,):
            irreducible = result
        count += 1
    print(
        "rank",
        n,
        "Casimir",
        casimir,
        "rotation types",
        count,
        "irreducible",
        irreducible,
    )


def singlet():
    def bidifferential(i, order):
        # First argument z^(3-i) w^i, second z^i w^(3-i).
        return sum(
            (-1) ** j * comb(order, j) * (perm(3 - i, order - j) * perm(i, j)) ** 2
            for j in range(order + 1)
        )

    assert (bidifferential(0, 1), bidifferential(1, 1)) == (9, 3)
    assert (bidifferential(0, 3), bidifferential(1, 3)) == (36, -12)
    # Coefficients from ((z+u w),(w+v z)) in the rotated relation (A4).
    ratios = [Q((-1) ** i, comb(3, i)) for i in range(4)]
    assert Q(-3, 2) * (ratios[0] - 3 * ratios[1]) == -3
    assert Q(bidifferential(0, 3) - 3 * bidifferential(1, 3), 24) == 3
    print("singlet coefficients, quartic Moyal-constant curvature", 0, 3, -3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    singlet()
    for rank in range(2, 9):
        trace_test(rank)
