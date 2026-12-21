"""Classical M2 checks using finite matrix symplectic reduction."""

from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import fmpq_mat as Mat

yangian = run_path(str(Path(__file__).with_name("highest.py")))["bracket"]


def identity(n):
    a = Mat(n, n)
    for i in range(n):
        a[i, i] = 1
    return a


def fixed(k, beta):
    """Basis z^m w^n of degree below k."""
    modes = [(j, d - j) for d in range(k) for j in range(d + 1)]
    size = len(modes)
    x, y = Mat(size, size), Mat(size, size)
    for j, (m, n) in enumerate(modes):
        d = m + n
        if d + 1 < k:
            x[modes.index((m + 1, n)), j] = 1
            y[modes.index((m, n + 1)), j] = 1
        if d:
            b = beta * (Q(1, 2) - Q(size, d * (d + 1)))
            if n:
                x[modes.index((m, n - 1)), j] = b * n
            if m:
                y[modes.index((m - 1, n)), j] = -b * m
    u = Mat(size, 1)
    u[0, 0] = 1
    v = beta * size * u.transpose()
    return x, y, u, v


def diagonal(size, beta):
    x, y = Mat(size, size), Mat(size, size)
    u = Mat(size, 1, [1] * size)
    v = beta * u.transpose()
    for i, j in product(range(size), repeat=2):
        if i == j:
            y[i, i] = i * i + 1
            x[i, i] = 2 * i - 1
        else:
            x[i, j] = -beta / (j * j - i * i)
    return x, y, u, v


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def algebra(data, beta):
    x, y, u, v = data
    size = x.nrows()
    assert x * y - y * x + u * v == beta * identity(size)

    @cache
    def sym(m, n):
        if m == n == 0:
            return identity(size)
        if m == 0:
            return y * sym(0, n - 1)
        if n == 0:
            return x * sym(m - 1, 0)
        return (m * x * sym(m - 1, n) + n * y * sym(m, n - 1)) / (m + n)

    @cache
    def moment(m, n):
        value = trace(sym(m, n))
        assert (v * sym(m, n) * u)[0, 0] == beta * value
        return value

    @cache
    def paired(i, j):
        if i > j:
            return paired(j, i)
        return trace(sym(*i) * sym(*j))

    def pb(i, j):
        m, n = i
        r, s = j
        first = m * s * paired((m - 1, n), (r, s - 1)) if m * s else 0
        second = n * r * paired((m, n - 1), (r - 1, s)) if n * r else 0
        return first - second

    return moment, pb


def positive(limit):
    return [(j, d - j) for d in range(1, limit + 1) for j in range(d + 1)]


def check_fixed(k, beta):
    size = k * (k + 1) // 2
    moment, pb = algebra(fixed(k, beta), beta)
    modes = positive(2 * k + 1)
    assert moment(0, 0) == size
    assert all(not moment(*mode) for mode in modes)
    table = Mat(len(modes), len(modes))
    for i, j in combinations(range(len(modes)), 2):
        left, right = modes[i], modes[j]
        d = sum(left)
        value = pb(left, right)
        table[i, j] = value
        table[j, i] = -value
        expect = Q(0)
        if d % 2 and left == right[::-1]:
            expect = Q(
                (-1) ** left[1] * size * factorial(d), comb(d, left[0]) * 4 ** (d // 2)
            )
            for h in range(1, d // 2 + 1):
                expect *= beta**2 * (1 - Q(2 * size, h * (h + 1)))
        assert value == expect, (k, left, right, value, expect)
    assert table.rank() == 2 * size
    print("SL2 fixed: N", size, "through degree", 2 * k + 1, "rank", table.rank())


def check_diagonal(size, beta):
    moment, pb = algebra(diagonal(size, beta), beta)
    count = 0
    for left, right in combinations(positive(7), 2):
        expect = Q(0)
        for (n, word), coefficient in yangian(left, right).items():
            factor = Q(coefficient.numerator, coefficient.denominator)
            expect += (
                factor
                * beta ** (2 * n)
                * (-(beta**2)) ** (len(word) - 1)
                * prod(moment(*mode) for mode in word)
            )
        value = pb(left, right)
        assert expect == value, (size, left, right, expect, value)
        count += 1
    print("diagonal Y: N", size, "Yangian brackets checked", count)


if __name__ == "__main__":
    for k in range(1, 7):
        check_fixed(k, Q(3, 2))
    for n in (1, 2, 3, 4, 5, 6):
        check_diagonal(n, Q(-2, 3))
