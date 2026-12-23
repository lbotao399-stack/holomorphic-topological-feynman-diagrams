"""Enumerate the seventh-order graphs and the linear changes independently."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod


def interactions(order, lower, changed=False):
    """Taylor coefficients in powers of the marked interaction terms."""
    names = ("I", "J", "K", "B", "C", "I5", "I6", "I7")
    signs = (1, 1, 1, -1, -1, 1, 1, 1)
    out = Counter()
    for r in range(order // 3 + 1):
        vertices = 10 * r + 2
        edges = 12 * r + 1
        remaining = order - 3 * r
        index = list(range(1, lower + 1))
        if changed:
            index += list(range(-order, -3))
        for count in range(min(vertices, remaining) + 1):
            for marks in combinations_with_replacement(index, count):
                if sum(map(abs, marks)) != remaining:
                    continue
                if changed and all(x > 0 for x in marks):
                    continue
                factors = (0,) * (vertices - count) + marks
                changed_indices = [-i for i in marks if i < 0]
                assert len(changed_indices) <= 1
                assert sum(3 + 2 * abs(j) for j in factors) - 2 * edges == 4 + 2 * order
                assert (
                    sum(10 * abs(j) - 5 for j in factors) + 5 * edges + 20 * r
                    == 10 * order - 5
                )
                triples, tail = divmod(sum(abs(j) % 3 for j in marks), 3)
                assert (
                    tail == order % 3
                    and sum(abs(j) // 3 for j in marks) + r + triples == order // 3
                )
                arrangements = factorial(vertices) // prod(
                    factorial(c) for c in Counter(factors).values()
                )
                scale = prod(signs[x] for x in factors if x >= 0)
                denominator = factorial(vertices) // factorial(vertices - count)
                value = Fraction(arrangements * scale, denominator)
                if changed:
                    j = changed_indices[0]
                    terms = tuple(names[x] for x in marks if x > 0)
                    out[j, 2 * r, terms, triples] += value
                else:
                    terms = tuple(names[x] for x in marks)
                    out[2 * r, terms, triples] += value
    return out


def check():
    seventh = interactions(7, 6)
    assert seventh == {
        (0, ("J", "I6"), 0): 1,
        (0, ("K", "I5"), 1): 1,
        (0, ("B", "C"), 0): 1,
        (2, ("C",), 0): -1,
        (2, ("J", "B"), 0): -1,
        (2, ("K", "K"), 1): Fraction(1, 2),
        (2, ("J", "J", "K"), 1): Fraction(1, 2),
        (2, ("J", "J", "J", "J"), 1): Fraction(1, 24),
        (4, ("J",), 0): 1,
    }
    for key in sorted(seventh):
        print("residual", key, seventh[key])
    for target in range(4, 8):
        delta = interactions(target, 6, True)
        expected = {(target, 0, (), 0): 1}
        if target >= 5:
            expected[target - 1, 0, ("J",), int(target % 3 == 0)] = 1
        if target >= 6:
            expected[target - 2, 0, ("K",), 1] = 1
        if target == 7:
            expected[4, 0, ("B",), 0] = -1
            expected[4, 2, (), 0] = 1
        assert delta == expected
        for key in sorted(delta):
            print("change", target, key, delta[key])
    odd = []
    for r in range(3):
        remaining = 14 - 6 * r
        for a in range(7, remaining + 1, 2):
            for b in range(a, remaining - a + 1, 2):
                odd.append((2 * r, a, b, remaining - a - b))
    assert odd == [(0, 7, 7, 0)]
    omitted = []
    for m in range(7, 15, 2):
        for w in range(0, m + 4, 2):
            if (m + w - 1) // 2 > 13:
                omitted.append((m, w))
    assert omitted == [(13, 16)]
    # Ignore the common powers of pi and t, retaining the sign from i^10.
    u = (-8) ** 2 * 2**10 * (-1) ** 5
    lam = Fraction(-1, 6)
    assert lam**3 == Fraction(u, 14155776)
    bracket = -1 / (2 * lam * u**2)
    assert bracket == Fraction(3, 2**32)
    print(
        "odd pairs",
        odd,
        "omitted odd counts",
        omitted,
        "self coefficient times pi^20",
        bracket,
    )
    windows = 0
    for k in range(7, 201):
        for width in range(1, (k - 1) // 2 + 1):
            assert 2 * (k - width) > k
            assert k - width + k > k + width
            assert k - width >= 4
            windows += 1
    print("linear ranges through order 200", windows)


if __name__ == "__main__":
    check()
