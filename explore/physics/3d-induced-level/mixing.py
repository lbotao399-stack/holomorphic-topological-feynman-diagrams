"""Two simplex laws for the abelian cycle. Ordinary, undivided jets."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod
import json


def rising(a, m):
    return prod((a + j for j in range(m)), start=F(1))


def check(ds):
    assert len(ds) >= 2 and len(ds) % 2 == 0
    assert all(type(j) is int and j >= 0 for j in ds)


def convolve(v, w):
    out = [F(0)] * (len(v) + len(w) - 1)
    for i, x in enumerate(v):
        for j, y in enumerate(w):
            out[i + j] += x * y
    return out


@cache
def single(j):
    return [comb(j, k) * rising(F(1, 2), j - k) * factorial(k) for k in range(j + 1)]


def exchangeable(ds):
    """Mean over all root assignments, no charge, factorial or bare factor."""
    check(ds)
    n = len(ds)
    poly = [1]
    for j in ds:
        if j:
            poly = convolve(poly, single(j))
    m = F(1)
    total = F(0)
    for k, c in enumerate(poly):
        total += m * c
        m *= F(n + 1 + 2 * k, 2 * (n + k))
    return total / rising(n + F(1, 2), sum(ds))


def cycle(ds, charges):
    """Rational coefficient of the emitted ghost, on n B jets alone."""
    n = len(ds)
    moment = exchangeable(ds)
    bare = F(2 ** (n - 1) * n * comb(n, n // 2), (n - 1) * factorial(2 * n))
    return moment * factorial(n) * bare * sum(F(q) ** (n + 1) for q in charges)


def bridge(n, D, k, a):
    """Ath moment in component k of the biased first-edge law."""
    assert n % 2 == 0 and n >= 2 and 0 <= k <= 2 * D and a >= 0
    return sum(
        comb(a, j) * rising(F(n + k, 2), a - j) * rising(F(1, 2), j) / (j + 1)
        for j in range(a + 1)
    ) / rising(n + D + F(1, 2), a)


def components(ds):
    """Direct multinomial expansion with sorted uniform moments."""
    check(ds)
    n = len(ds)
    weights = [F(0)] * (2 * sum(ds) + 1)
    layers = []
    for d in ds:
        terms = []
        for i in range(d + 1):
            for j in range(d - i + 1):
                # i choices of r^2, j of r times the angular coordinate
                for l in range(2 * i + j + 1):
                    terms.append(
                        (
                            2 * i + j,
                            j,
                            2 * (d - i) - j + l,
                            comb(d, i)
                            * comb(d - i, j)
                            * 2**j
                            * comb(2 * i + j, l)
                            * (-1) ** l,
                        )
                    )
        layers.append(terms)
    for row in product(*layers):
        k, b, u = 0, 0, 0
        c = F(1)
        for i, (r, z, p, v) in enumerate(row, 1):
            k += r
            b += z
            u += p
            c *= F(v * i, i + u)
        m = (b + 1) // 2
        weights[k] += c * rising(F(1, 2), m) / rising(F(n, 2), m)
    assert all(c > 0 for c in weights)
    return weights


def tuples(n, d):
    if n == 1:
        yield (d,)
    else:
        for a in range(d + 1):
            for row in tuples(n - 1, d - a):
                yield (a,) + row


def main():
    from coulomb import moment

    results = []
    for n, max_d in [(2, 8), (4, 6), (6, 4), (8, 3), (10, 2)]:
        checks = Counter()
        for d in range(max_d + 1):
            sums = Counter()
            size = Counter()
            for ds in tuples(n, d):
                key = tuple(sorted(ds))
                sums[key] += moment(ds)
                size[key] += 1
                checks["ordered"] += 1
                if d <= 4:
                    w = components(ds)
                    assert w == components(ds[::-1])[::-1]
                    norm = prod(rising(F(3, 2), j) for j in ds) / rising(n + F(1, 2), d)
                    for a in range(7):
                        assert norm * sum(
                            x * bridge(n, d, k, a) for k, x in enumerate(w)
                        ) == moment(ds, a)
                        checks["marked"] += 1
            for key, v in sums.items():
                assert v == size[key] * exchangeable(key)
                checks["partitions"] += 1
        results.append(dict(n=n, degree=max_d, **checks))
    samples = []
    for ds in [
        (1, 2),
        (2, 0, 1, 3),
        (1,) * 6,
        (5, 3, 2, 1, 1, 0, 0, 0),
        (2,) * 48,
        (1,) * 120,
    ]:
        m = exchangeable(ds)
        assert (
            sum(exchangeable(ds[:i] + (d + 1,) + ds[i + 1 :]) for i, d in enumerate(ds))
            == m
        )
        assert cycle(ds, [1, -1]) == 0
        samples.append(
            dict(
                jets=dict(Counter(ds)), mean=str(m), charges_1_2=str(cycle(ds, [1, 2]))
            )
        )
    print(
        json.dumps(
            dict(
                tests=results,
                samples=samples,
                bridge_2013=list(map(str, components((2, 0, 1, 3)))),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
