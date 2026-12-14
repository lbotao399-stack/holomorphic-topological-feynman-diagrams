"""Positive two-edge insertions preserving response moments in bulk3."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod
import json


def up(a, k):
    return prod(range(a, a + k))


def moment(N, i):
    return Q(up(3, i) * up(5, N - i), up(8, N))


def candidates(N, degree):
    mu = Q(3 * N, 8)
    v = Q(5 * N * (N + 8), 192)
    skew = Q(N + 4, 20)
    for x, y in combinations(range(N + 1), 2):
        if (mu - x) * (y - mu) != v:
            continue
        if degree == 3 and x + y != 2 * mu + skew:
            continue
        yield x, y


def check(N, x, y):
    mu = Q(3 * N, 8)
    a, b = (y - mu) / (y - x), (mu - x) / (y - x)
    c, d = a / moment(N, x), b / moment(N, y)

    def integral(j):
        return c * moment(N + j, x + j) + d * moment(N + j, y + j)

    hits = []
    for j in range(5):
        t = integral(j) - moment(j, j)
        if t:
            hits.append(j)
    if N == 1:
        assert not hits
    else:
        assert hits[0] == (4 if x + y == 2 * mu + Q(N + 4, 20) else 3)
    return dict(
        size=N, nodes=[x, y], coefficients=[str(c), str(d)], first_loss=hits[:1]
    )


def branches(bound):
    for k, y in [(1, 1), (2, 3)]:
        while 5 * k - 4 <= bound:
            assert 8 * k * k - 3 * y * y == 5 and y % 2
            yield 5 * k - 4, (4 * k - 3 - y) // 2, (4 * k - 3 + y) // 2
            k, y = 5 * k + 3 * y, 8 * k + 5 * y


def test(bound=100):
    good = []
    pairs = []
    for N in range(1, bound + 1):
        # Direct moments of the counts, independent of the Pell recursion.
        mass = [comb(N, i) * moment(N, i) for i in range(N + 1)]
        assert sum(mass) == 1
        mu = sum(i * u for i, u in enumerate(mass))
        v = sum((i - mu) ** 2 * u for i, u in enumerate(mass))
        m3 = sum((i - mu) ** 3 * u for i, u in enumerate(mass))
        assert (
            mu == Q(3 * N, 8)
            and v == Q(5 * N * (N + 8), 192)
            and m3 / v == Q(N + 4, 20)
        )
        for i in range(N + 1):
            assert (moment(N + 1, i + 1) / moment(N, i) == moment(1, 1)) == (
                N % 8 == 0 and 8 * i == 3 * N
            )
        for x, y in candidates(N, 2):
            rec = check(N, x, y)
            if rec["first_loss"] != [3]:
                good.append([N, x, y])
            pairs.append(rec)
    assert good == [list(v) for v in sorted(branches(bound))]
    assert good == [[1, 0, 1], [6, 1, 4], [36, 8, 21], [91, 21, 52]]
    return dict(
        bound=bound,
        pairs=pairs,
        through_three=good,
        single_at_eight=str(1 / moment(8, 3)),
    )


if __name__ == "__main__":
    print(json.dumps(test(), indent=1))
