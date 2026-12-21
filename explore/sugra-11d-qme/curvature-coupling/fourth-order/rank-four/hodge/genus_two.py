"""Direct Hodge integral by expanding one divisor at a time, without the sewing equation."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod


def integrate(g, rows, powers):
    # Forget momentum coordinates already absent from all remaining divisors.
    keep = [i for i, v in enumerate(powers) if v]
    data = tuple(sorted((tuple(p[i] for i in keep), d) for p, d in rows))
    return value(g, data, tuple(powers[i] for i in keep))


@cache
def splits(powers, n):
    return [tuple(u) for u in product(*(range(i + 1) for i in powers)) if sum(u) == n]


@cache
def value(g, rows, powers):
    n = len(rows)
    assert sum(powers) + sum(d for _, d in rows) == 2 * g - 3 + n
    if not powers:
        # Faber-Pandharipande Thm 1, with the factor 24^g retained.
        return (
            F(factorial(2 * g - 3 + n), prod(factorial(d) for _, d in rows))
            * (1, 1, F(7, 10))[g]
        )
    if g == 0 or not any(p[0] for p, d in rows):
        return F(0)
    assert all(sum(z) == 0 for z in zip(*(p for p, d in rows)))
    rest = (powers[0] - 1,) + powers[1:]
    total = F(0)
    for i, (p, d) in enumerate(rows):
        if p[0]:
            total += p[0] ** 2 * integrate(
                g, rows[:i] + ((p, d + 1),) + rows[i + 1 :], rest
            )
    # Count an unordered split once by keeping label 0 on the left.
    for size in range(1, n):
        for labels in combinations(range(1, n), size - 1):
            subset = {0, *labels}
            a = tuple(rows[i] for i in range(n) if i in subset)
            b = tuple(rows[i] for i in range(n) if i not in subset)
            k = tuple(map(sum, zip(*(p for p, d in a))))
            if not k[0]:
                continue
            left = a + ((tuple(-e for e in k), 0),)
            right = b + ((k, 0),)
            for h in range(g + 1):
                remain = 2 * h - 2 + size - sum(d for p, d in a)
                if remain < 0 or remain > sum(rest):
                    continue
                for part in splits(rest, remain):
                    comp = tuple(t - s for t, s in zip(rest, part))
                    x = integrate(h, left, part)
                    if x:
                        total -= k[0] ** 2 * x * integrate(g - h, right, comp)
    return total / (2 * powers[0])


def det(rows):
    return sum(
        (-1) ** sum(i > j for i, j in combinations(order, 2))
        * prod(row[x] for row, x in zip(rows, order))
        for order in permutations(range(4))
    )


def compare(momenta):
    value.cache_clear()
    assert not any(map(sum, zip(*momenta)))
    g = (len(momenta) - 3) // 2
    computed = integrate(g, tuple((p, 0) for p in momenta), (g,) * 4)
    if g == 1:
        predicted = det(momenta[:4]) ** 2
    else:
        v = 0
        for i in range(7):
            others = [j for j in range(7) if j != i]
            for group in combinations(others[1:], 2):
                a = (others[0], *group)
                b = tuple(j for j in others if j not in a)
                v += (
                    det([momenta[j] for j in (i, *a)]) ** 2
                    * det([momenta[j] for j in (i, *b)]) ** 2
                )
        predicted = F(v, 10)
    print(
        "genus",
        g,
        "direct",
        computed,
        "determinants",
        predicted,
        "states",
        value.cache_info().currsize,
        flush=True,
    )
    assert computed == predicted


if __name__ == "__main__":
    e = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    compare((*e, (-1, -1, -1, -1)))
    compare((*e, (-1, -1, 0, 0), (0, 0, -1, 0), (0, 0, 0, -1)))
    compare((*e, (1, 0, 1, -1), (-1, 2, -1, 1), (-1, -3, -1, -1)))
