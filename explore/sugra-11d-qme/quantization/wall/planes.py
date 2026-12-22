"""Exterior powers of the cubic and Bott tests for the scalar shear exclusions."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations


def cubic_weights(r):
    for i in range(r):
        for j in range(i, r):
            for k in range(j, r):
                yield tuple((i, j, k).count(a) for a in range(r))


@cache
def exterior(r):
    weights = list(cubic_weights(r))
    series = [Counter() for _ in range(len(weights) + 1)]
    series[0][(0,) * r] = 1
    for w in weights:
        for j in reversed(range(len(weights))):
            for t, m in series[j].items():
                series[j + 1][tuple(a + b for a, b in zip(t, w))] += m
    result = []
    for j, a in enumerate(series):
        terms = Counter()
        for w in a:
            if tuple(sorted(w, reverse=True)) != w:
                continue
            n = sum(
                (-1) ** sum(x > y for x, y in combinations(p, 2))
                * a[tuple(z + p[i] - i for i, z in enumerate(w))]
                for p in permutations(range(r))
            )
            assert n >= 0
            if n:
                terms[w] = n
        result.append(terms)
    return result


def bott(d, lam):
    n = d // 2
    wt = lam + (0,) * (n - len(lam))
    rho = tuple(d - 2 * i - 2 for i in range(n))
    z = [2 * i + j for i, j in zip(wt, rho)]
    if len({abs(x) for x in z}) < n or (d % 2 and 0 in z):
        return -1, ()
    j = sum(int(i + k < 0) + int(i - k < 0) for i, k in combinations(z, 2))
    j += (d % 2) * sum(i < 0 for i in z)
    ns = sorted(map(abs, z), reverse=True)
    if not d % 2 and sum(i < 0 for i in z) % 2:
        ns[-1] *= -1
    return j, tuple((i - k) // 2 for i, k in zip(ns, rho))


def terms(d, shape):
    r = len(shape)
    for j, coeff in enumerate(exterior(r)):
        for weight, m in coeff.items():
            base = tuple(shape[-1] - i for i in reversed(weight))
            if shape[0] == shape[-1]:
                yield j, base, m
            else:
                assert shape == (7, 6, 6)
                for i in range(r):
                    if not i or base[i] < base[i - 1]:
                        yield j, base[:i] + (base[i] + 1,) + base[i + 1 :], m


def check(d, shape):
    bad = Counter()
    incoming = Counter()
    for j, lam, m in terms(d, shape):
        degree, highest = bott(d, lam)
        if j >= 2 and degree == j - 1:
            bad[j, lam, highest] += m
        if (
            d == 10
            and j == 11
            and degree == 9
            and lam in ((3, -4, -4, -4), (5, -4, -4, -6))
        ):
            incoming[lam, highest] += m
    print(
        "slots", d, "shape", shape, "possible incoming higher terms", sum(bad.values())
    )
    if d == 10:
        assert bad == {(10, (6, -4, -4, -4), (6, 0, 0, 0, 0)): 1}
        assert incoming == {
            ((3, -4, -4, -4), (3, 0, 0, 0, 0)): 1,
            ((5, -4, -4, -6), (5, 2, 0, 0, 0)): 1,
        }
        print("at total degree -1", *bad)
        print("selected previous terms", *incoming)
    else:
        assert not bad


if __name__ == "__main__":
    check(8, (7, 6, 6))
    check(9, (5, 5, 5, 5))
    check(10, (6, 6, 6, 6))
