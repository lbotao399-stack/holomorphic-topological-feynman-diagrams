"""Exact checks of the regular quadratic pencil and its absolute classes."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, prod

ROOTS = (0, 1, 2, 3, 7)
P = 1009


def monomials(j):
    return combinations_with_replacement(range(5), j)


def sign(slots):
    return (-1) ** sum(i > j for k, i in enumerate(slots) for j in slots[k + 1 :])


def add(column, key, value):
    column[key] = (column.get(key, 0) + value) % P
    if not column[key]:
        del column[key]


def rank(columns):
    pivots = {}
    for col in columns:
        while col:
            key = min(col)
            value = col[key]
            other = pivots.get(key)
            if other is None:
                inverse = pow(value, -1, P)
                pivots[key] = {k: v * inverse % P for k, v in col.items()}
                break
            for k, v in other.items():
                add(col, k, -value * v)
    return len(pivots)


def vector_columns(j):
    # A monomial vector x^m times the i-th axis. Take divergence and
    # d(YQ) wedge dR - d(YR) wedge dQ in separate output blocks.
    for mon in monomials(j):
        for i, lam in enumerate(ROOTS):
            col = {}
            for k, index in enumerate(mon):
                if index == i:
                    add(col, ((), mon[:k] + mon[k + 1 :]), 1)
            q = (*mon, i)
            for k, index in enumerate(q):
                rest = q[:k] + q[k + 1 :]
                for s, mu in enumerate(ROOTS):
                    if index != s:
                        axes = index, s
                        key = tuple(sorted(axes)), tuple(sorted((*rest, s)))
                        add(col, key, sign(axes) * (mu - lam))
            yield col


def form_columns(j, multiply):
    # d(x^m dx_i) spans all homogeneous closed two-forms.
    for mon in monomials(j + 1):
        for i in range(5):
            col = {}
            for k, index in enumerate(mon):
                if index == i:
                    continue
                rest = mon[:k] + mon[k + 1 :]
                axes = index, i
                if not multiply:
                    add(col, (tuple(sorted(axes)), rest), sign(axes))
                    continue
                for b, c in combinations(sorted(set(range(5)) - set(axes)), 2):
                    four = (*axes, b, c)
                    key = tuple(sorted(four)), tuple(sorted((*rest, b, c)))
                    add(col, key, sign(four) * (ROOTS[c] - ROOTS[b]))
            yield col


def w(j):
    if j < 0:
        return 0
    return 5 * comb(j + 5, 4) - comb(j + 6, 4)


def v(j):
    if j < 0:
        return 0
    return 5 * comb(j + 4, 4) - comb(j + 3, 4)


def kernel(j):
    if j < 1:
        return 0
    return 2 * comb(j + 4, 4) - (j // 2 + 2 if j % 2 == 0 else 0)


def adjoint():
    print("j W_j K_j rank(H wedge) V_j dim(vector kernel) S_j")
    for j in range(6):
        forms = rank(form_columns(j, False))
        wedge = rank(form_columns(j, True))
        cycles = 5 * comb(j + 4, 4) - rank(vector_columns(j))
        assert forms == w(j) and forms - wedge == kernel(j)
        assert cycles == w(j - 2) - kernel(j - 2)
        sj = kernel(j) - v(j - 1) + w(j - 3) - kernel(j - 3)
        print(j, forms, forms - wedge, wedge, v(j), cycles, sj)


def gaussian():
    def rising(a, n):
        return prod((a + j) for j in range(n))

    half = Fraction(1, 2)
    count = 0
    for n in range(1, 25):
        for m in range(n + 1):
            b = n - m
            value = m * rising(half, b) * factorial(m)
            if b:
                value -= b * rising(half, b - 1) * factorial(m + 1)
                assert value == rising(half, b - 1) * factorial(m) * (half * m - n)
            else:
                assert value == m * factorial(m)
            assert value
            count += 1
    print(count, "nonzero Gaussian leading coefficients")


def orbit():
    def invariants(a, b, c, d, e):
        return tuple(Fraction((x - a) * (b - c), (x - c) * (b - a)) for x in (d, e))

    same = [p for p in permutations(ROOTS) if invariants(*p) == invariants(*ROOTS)]
    assert same == [ROOTS]
    print("ordered roots with unchanged cross-ratios:", *same)
    for k in range(7, 250):
        t = 2 * k - 3
        l, h, a = 3, 2 * t + 3, t + 4
        assert 10 + l - a + h == t + 12
        assert -5 - a + 3 * h == 5 * t
        assert 4 * h - 3 * (5 + a) == 5 * (t - 3)
        assert (4 * h - 3 * (5 + a)) % 10 == 0
        assert sum((t, 1, 1, 1, 1)) == a
    print("degree and stabilizer equations: orders 7 through 249")


if __name__ == "__main__":
    adjoint()
    gaussian()
    orbit()
