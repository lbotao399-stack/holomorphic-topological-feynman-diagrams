"""Degree bounds at the exceptional cubic and the first nonlinear variation."""

from collections import Counter
from itertools import combinations
from sympy import Rational, diff, expand, symbols


def slots(cost, minimum=(3, 0)):
    if not cost:
        yield ()
        return
    for j in range(3, cost + 3):
        for k in range(j + 1):
            if (j, k) < minimum:
                continue
            for tail in slots(cost - j + 2, (j, k)):
                yield ((j, k),) + tail


def profiles(budget):
    for b in range(budget // 2 + 1):
        for a in range(budget - 2 * b + 1):
            for c in range(a + 1):
                for term in slots(budget - 2 * b - a):
                    if sum(k for j, k in term) - c == 16:
                        yield a, b, c, term


def check():
    for size in [1, 3, 5]:
        cost = sum(6 * p - 5 for p in range(size))
        print("ghosts", size, "minimum cost", cost)
    for pair in combinations(range(1, 6), 2):
        budget = (17 + 5 - sum(6 * p - 5 for p in pair)) // 2
        if budget < 0:
            continue
        costs = [3 * p - 1 for p in pair]
        assert min(3 * p - 1 for p in range(1, 6) if p not in pair) > budget
        if sum(costs) <= budget:
            assert pair == (1, 2) and sum(costs) == budget
            print("two paired inputs", pair, "maximum z count", 1 + 1 + 2)
        terms = list(profiles(budget))
        print("pair", pair, "budget", budget, "profiles", len(terms))
        if pair != (1, 2):
            assert not terms
            continue
        print(
            "z^3 x multiplicities",
            sorted(Counter(t.count((3, 3)) for *_, t in terms).items()),
        )
        for a, b, c, t in terms:
            assert t.count((3, 3)) >= 2 and max(j for j, k in t) <= 5
            assert sum(j - 2 for j, k in t) + a + 2 * b == budget
            # Replace the low slot by the one of order 8; remove ghost 2.
            primitive = list(t)
            primitive.remove((3, 3))
            primitive.append((8, 2))
            assert 2 * (sum(j - 2 for j, k in primitive) + a + 2 * b) - 5 + 1 == 20
            assert sum(k for j, k in primitive) - c == 15


def variation():
    x = symbols("x1:5")
    z = symbols("z")
    R = sum(t**3 for t in x) + x[0] * x[1] * x[2]
    for p in [1, 2]:
        for k in [0, 1, 2, 3]:
            b = 4 - k
            W = z**k * x[0] ** b
            g = p * R ** (p - 1) * diff(W, z)
            horizontal = [-v * g / (4 + 3 * (p - 1) + b) for v in x]
            assert expand(g + sum(diff(t, v) for t, v in zip(horizontal, x))) == 0
            actual = R**p * diff(W, z) + sum(
                t * diff(R, v) for t, v in zip(horizontal, x)
            )
            expected = Rational(b + 1, b + 3 * p + 1) * R**p * diff(W, z)
            assert expand(actual - expected) == 0
    print("z^3 x to z^2 R^2 x", Rational(3 * (1 + 1), 1 + 3 * 2 + 1))


if __name__ == "__main__":
    check()
    variation()
