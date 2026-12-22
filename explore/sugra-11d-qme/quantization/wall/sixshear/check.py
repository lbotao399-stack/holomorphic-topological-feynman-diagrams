"""The exceptional quadratic ghost on six slots and its cubic obstruction."""

import sys
from collections import Counter
from itertools import permutations
from math import factorial, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from shear8 import (
    casimir,
    content,
    corners,
    cubic,
    exchange,
    one,
    quadratic_problem,
    scalar,
    scalar_excluded,
    strips,
    trace_allowed,
    transpose,
)


def quadratic(s):
    items = {}
    for t in strips(s, 2):
        k = 2 * (6 + content(s) - content(t) - 1)
        assert k == casimir(s, 6) - casimir(t, 6) >= 0
        assert (k == 0) == quadratic_problem(6, s, t)
        items[t] = k
    print(s, "two-strips", items)
    return [t for t in items if not items[t]]


def determinant(n):
    # Four bits per exponent in a four-by-four matrix.
    out = Counter()
    for p in permutations(range(n)):
        key = sum(1 << (4 * (4 * i + j)) for i, j in enumerate(p))
        out[key] = (-1) ** sum(i > j for l, i in enumerate(p) for j in p[l + 1 :])
    return out


def multiply(left, right):
    out = Counter()
    for i, a in left.items():
        for j, b in right.items():
            out[i + j] += a * b
    return {k: v for k, v in out.items() if v}


def differentiate(left, right):
    out = Counter()
    for i, a in left.items():
        positions = [k for k in range(0, 64, 4) if i >> k & 15]
        for j, b in right.items():
            w = prod((j >> k) & 15 for k in positions)
            if w:
                out[j - i] += w * a * b
    return {k: v for k, v in out.items() if v}


def pairing(left, right):
    return sum(
        a * right.get(i, 0) * prod(factorial(i >> k & 15) for k in range(0, 64, 4))
        for i, a in left.items()
        if i in right
    )


def minor_product(*factors):
    value = {0: 1}
    for n in factors:
        value = multiply(value, determinant(n))
    return value


def test_pairing():
    source = minor_product(3, 3, 3, 3, 4, 4)
    target = multiply(minor_product(3, 2, 2, 2, 4, 4), {3 << 40: 1})
    m = pairing(source, target)
    for n, weight, rest in [
        (4, 1008, (3, 3, 3, 3, 4)),
        (4, 336, (3, 3, 3, 3)),
        (3, 120, (3, 3, 3)),
    ]:
        after = differentiate(determinant(n), source)
        source = minor_product(*rest)
        assert after == {k: weight * v for k, v in source.items()}
    reduced = multiply(minor_product(2, 2, 2), {3 << 40: 1})
    assert pairing(source, reduced) == pairing(reduced, reduced) == 864
    assert m == 1008 * 336 * 120 * 864
    print("minor pairing", m)


def main():
    assert __debug__
    s = (6, 6, 6, 2)
    for i in range(8, 13):
        shape = (i, 16 - i, 1, 1, 1, 1)
        assert one(shape)
        rho = next(
            c
            for c in corners(shape)
            if not scalar(c) and transpose(c)[:4] == (6, 2, 2, 2)
        )
        a = transpose(rho)[:4]
        assert sum(rho) - sum(a) - 1 == 6 and tuple(8 - j for j in a[::-1]) == s
        print(shape, "corner", rho)
    assert not trace_allowed(6, s)
    assert quadratic(s) == [(6, 6, 6)]
    assert quadratic((6, 6, 3, 2)) == [(6, 6, 3)]
    assert strips((6, 6, 6), 3) == ((6, 6, 3),)
    assert (6, 6, 3, 2) in strips(s, 3)
    assert transpose((6, 6, 6)).count(3) == 6
    test_pairing()
    for k in range(3, s[0] + 1):
        terms = [t for t in strips(s, k) if trace_allowed(6, t)]
        assert terms == [(6, 6, 8 - k)] and all(cubic(6, t) for t in terms)
        print("degree", k, "harmonic", terms)
        if k == 3:
            assert exchange(s, terms, k)
            values = [
                content(s) - 2 * content(t) + content(u)
                for t in terms
                for u in strips(t, k)
            ]
            assert sorted(values) == [-9, -5]
            print("exchange", values)
    pole = [t for k in range(7) for t in strips(s, k)]
    assert all(scalar_excluded(5, t) for t in pole)
    print("excluded pole types", len(pole))


if __name__ == "__main__":
    main()
