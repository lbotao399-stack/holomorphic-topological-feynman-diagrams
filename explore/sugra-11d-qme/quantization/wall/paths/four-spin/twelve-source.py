"""Spinor orders and auxiliary coefficients in the twelve-current calculation."""

from itertools import product

assert __debug__


def symbols(total, first, last):
    for h in range(first, last + 1):
        q = total - 2 - h
        for x, b, c in product(range(6), range(11), range(2)):
            rest = q - x - 3 * b - 5 * c
            if rest >= 0 and rest % 2 == 0:
                yield h, x, b, c, rest // 2


def tests(total, first, last):
    high, reduced = [], []
    for h, x, b, c, s in symbols(total, first, last):
        m = x + b + c
        for order in range(m - 7, -1, -2):
            level = 2 * s + m + order
            assert level <= total - 2 - h - 4
            if level == 19:
                assert b + c > 0
                print("excluded at 19", total, h, m, order, x, b, c, s)
            if level > 19:
                high.append((h, m, order, x, b, c, s, level))
        if x == 0 and m % 2 and 2 * s + m > 19:
            reduced.append((h, b, c, s, 2 * s + m))
    return high, reduced


def source_terms():
    assert tests(28, 3, 6)[0] == []
    assert tests(27, 3, 6)[1] == []
    high, _ = tests(27, 0, 5)
    assert high == [(0, 7, 0, 5, 2, 0, 7, 21)]
    _, reduced = tests(26, 0, 5)
    assert reduced == [(1, 1, 0, 10, 21)]
    print("remaining high error and homogeneous representatives")
    print(high, reduced)


def operators():
    # F_i has q=20-i, and a degree-one equation with the same q at h=i+1.
    for i in range(3, 10):
        assert i + 1 + (20 - i) == 21
        vector_sites = i + 1 - 5
        if vector_sites >= 0:
            assert 22 - 6 - 5 + 5 - vector_sites == 20 - i
            print("paired equation h, q, sites in R", i + 1, 20 - i, vector_sites)
    for name, i, exponent in (
        ("F3", 3, 2),
        ("F4", 4, 2),
        ("F5", 5, 2),
        ("Z", 5, 2),
        ("C", 5, 2),
        ("Y", 5, 3),
    ):
        explicit = 29 - 24 - i
        assert 0 <= explicit <= 2 and i + explicit + 1 == 6
        assert 10 * exponent > 0
        print("operator, explicit, base minimum", name, explicit, 10 * exponent)


def pole():
    for grade in range(-70, 7):
        for order in range(56):
            ends = 17 - grade + 2 * order
            assert ends % 2 or ends // 2 - order >= 6
    print("pole output discarded whenever even")


if __name__ == "__main__":
    source_terms()
    operators()
    pole()
