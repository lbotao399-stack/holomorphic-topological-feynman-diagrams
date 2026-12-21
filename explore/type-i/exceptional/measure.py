"""Two four-vector, two-gauge hexagons and the recovered bulk coupling."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod


def root_trace(order):
    """First Cartan coordinate on the adjoint of one E8."""
    roots = []
    for i, j in combinations(range(8), 2):
        roots.extend(
            (x if i == 0 else 0) + (y if j == 0 else 0)
            for x, y in product((-1, 1), repeat=2)
        )
    roots.extend(F(row[0], 2) for row in product((-1, 1), repeat=8) if prod(row) == 1)
    assert len(roots) == 240
    return sum(x**order for x in roots)


def wheel(target):
    # p_j(v_i) is +1 on the target, -1 on gauge slot 0.
    # For every cyclic order expand the four incoming currents in the
    # six simplex fractions and integrate each monomial before summing.
    histogram = Counter()
    for perm in permutations(range(1, 6)):
        order = (0, *perm)
        terms = []
        for i, j in enumerate(target, 2):
            assert i != j
            partial = []
            x = 0
            for v in order:
                x += int(v == j) - int(v == 0)
                partial.append(x)
            assert x == 0
            at = partial[order.index(i) - 1]
            assert at == partial[order.index(i)]
            terms.append(
                [(k, at - value) for k, value in enumerate(partial) if at != value]
            )
        value = 0
        for choices in product(*terms):
            indices, values = zip(*choices)
            value += prod(values) * prod(
                factorial(m) for m in Counter(indices).values()
            )
        histogram[value] += 1
    assert sum(histogram.values()) == factorial(5)
    total = sum(a * m for a, m in histogram.items())
    print(
        "targets",
        target,
        "non-normalized moments with multiplicities",
        sorted(histogram.items()),
    )
    print("simplex numerator", total, "scalar", F(total, factorial(9)))
    return F(total, factorial(9)) * root_trace(2) / 2


def trace4(target):
    # Symmetric fourth trace and square of the second trace.
    def entry(i, j):
        return int(target[i - 2] == j)

    u = p2 = 0
    for i, j, k, l in permutations(range(2, 6)):
        u += entry(i, j) * entry(j, k) * entry(k, l) * entry(l, i)
        p2 += entry(i, j) * entry(j, i) * entry(k, l) * entry(l, k)
    return F(u, 24), F(p2, 24)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    moments = tuple(root_trace(j) for j in (2, 4, 6))
    assert moments == (60, 36, 30)
    print("adjoint moments", *moments)
    single, double = (3, 4, 5, 2), (3, 2, 5, 4)
    h1, h2 = map(wheel, (single, double))
    assert (h1, h2) == (F(1, 24), F(5, 24))
    (u1, t1), (u2, t2) = map(trace4, (single, double))
    assert (u1, t1, u2, t2) == (F(1, 6), 0, 0, F(1, 3))
    # The mixed tree in the second trial contributes (tr R^2)^2/2.
    u = h1 / u1
    t = h2 / t2 - F(1, 2)
    assert (u, t) == (F(1, 4), F(1, 8))
    print("heat", h1, h2, "quartic coefficients on tr R^4 and (tr R^2)^2", u, t)
    # Use the two structures independently, leaving lambda free.
    ratio = -F(2, 3) * u
    assert ratio == F(4, 3) * (t - F(1, 4)) == -F(1, 6)
    print("lambda/(g rho^2)", ratio)
    # g rho^3 / hbar = -1/(8(2 pi i)^5).
    bulk = ratio**3 * F(-1, 8**2 * 2**10)
    assert bulk == F(1, 14155776)
    print("pi^10 lambda^3/(g hbar^2)", bulk)
    assert 3483648 * bulk == F(63, 256)
    print("bulk remainder in units of g hbar^2/pi^10", 3483648 * bulk - F(63, 256))
