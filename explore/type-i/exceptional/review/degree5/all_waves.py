"""Test all 4^4 transverse basis assignments of the two-gauge four-vector hexagon."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial, prod

vectors = (2, 3, 4, 5)
orders = list(permutations(range(1, 6)))
targets = list(product(*[[j for j in range(1, 6) if i != j] for i in vectors]))


def cycles(p):
    left = set(range(4))
    while left:
        i = next(iter(left))
        cycle = []
        while i in left:
            cycle.append(i)
            left.remove(i)
            i = p[i]
        yield tuple(cycle)


# A simplex monomial with multiplicities m_k receives prod(m_k!) = the
# number of permutations of the four choices preserving their assigned indices.
types = Counter(tuple(sorted(tuple(sorted(c)) for c in cycles(p)))
                for p in permutations(range(4)))


@cache
def numerator(intervals):
    # For each cycle all simplex indices coincide. Its multiplicity is
    # the cardinality of the intersection of the chosen index intervals.
    return sum(n * prod(max(0, min(intervals[i][1] for i in c)
                              - max(intervals[i][0] for i in c))
                        for c in t)
               for t, n in types.items())


def wheel(target):
    # Cumulative value -1 from vertex 0 to the vertex preceding its target.
    # Subtracting its average gives the prefix mass for a late vector and
    # minus the complementary mass for an early vector.
    total = 0
    for order in orders:
        sign = 1
        intervals = []
        for v, j in zip(vectors, target):
            n = order.index(j) + 1
            if order.index(v) + 1 > n:
                intervals.append((0, n))
            else:
                intervals.append((n, 6))
                sign *= -1
        total += sign * numerator(tuple(sorted(intervals)))
    return total


def sew(target):
    # Each vector row is +1 at its target, -1 at gauge 0.
    arrows = dict(zip(vectors, target))
    quartic = sum(all(arrows[p[i - 1]] == p[i] for i in range(4))
                  for p in permutations(vectors))
    square = sum(all(arrows[p[i ^ 1]] == p[i] for i in range(4))
                 for p in permutations(vectors))
    # At a reciprocal vector pair the tree coefficient is (-2)*(-1/2)/6 before the common 1/2.
    mixed = sum(arrows[i] == j and arrows[j] == i and
                arrows[k] == l and arrows[l] == k and i < j and k < l
                for i, j, k, l in permutations(vectors))
    assert F(mixed, 6) == F(square, 24)
    # At the gauge pair the quadratic coefficient is 2.
    return F(mixed, 12), (F(quartic, 4) + F(square, 8)) / 24


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cases = Counter()
    for target in targets:
        n = wheel(target)
        a, b = sew(target)
        assert 30 * F(n, factorial(9)) == a + b, (target, n, a, b)
        cases[n, a, b] += 1
    assert sum(cases.values()) == 256
    for (n, mixed, pure), count in sorted(cases.items()):
        print("waves", count, "numerator", n, "mixed", mixed, "pure", pure)
