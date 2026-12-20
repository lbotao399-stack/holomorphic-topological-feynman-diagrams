"""Exact determinant-sector weight spaces and ranks of products of linear maps."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import pairwise, product
from math import comb, prod

from spin import compositions, rank


@lru_cache(None)
def partitions(d, slots, lower=0):
    if not slots:
        return ((),) if d == 0 else ()
    return tuple(
        (v, *p)
        for v in range(lower, 1 + d // slots)
        for p in partitions(d - v, slots - 1, v)
    )


def restriction_columns(colours, degree):
    """Remove the within-colour Vandermondes, then set one variable of each colour to z."""
    for d in compositions(degree, len(colours)):
        for p in product(*(partitions(v, n) for n, v in zip(colours, d))):
            column = Counter()
            for selected in product(*(set(t) for t in p)):
                unselected = tuple(
                    t[: t.index(v)] + t[t.index(v) + 1 :] for t, v in zip(p, selected)
                )
                column[sum(selected), unselected] += 1
            yield column


def inverse_series(sizes, degree):
    out = [1] + [0] * degree
    for n in sizes:
        for i in range(1, n + 1):
            for d in range(i, degree + 1):
                out[d] += out[d - i]
    return out


def kernel(colours, degree):
    out = [0] * (degree + 1)
    for m in range(1 + min(colours)):
        shift = comb(m, 2)
        if shift > degree:
            continue
        for d, c in enumerate(
            inverse_series((m, *(n - m for n in colours)), degree - shift)
        ):
            out[d + shift] += (-1) ** m * c
    return out


def check_kernel(colours, degree):
    expected = kernel(colours, degree)
    total = inverse_series(colours, degree)
    for d, w in enumerate(expected):
        columns = list(restriction_columns(colours, d))
        assert len(columns) == total[d]
        observed = len(columns) - rank(columns)
        assert observed == w, (colours, d, observed, w)
    if len(set(colours)) == 1:
        K, t = len(colours), colours[0]
        a, b = divmod(t, K - 1)
        first = (t * t + (K - 1) * a * a + (2 * a + 1) * b) // 2
        assert first <= degree and not any(expected[:first])
        assert expected[first] == comb(K - 1, b)
    print("colour", colours, "kernel above Fermi degree", expected)


def qfact(n, q):
    return prod(1 - q**i for i in range(1, n + 1))


def predicted(colours, r, p):
    q = Fraction(1, p)
    sizes = [n - r for n in colours]
    return (
        prod(qfact(n, q) for n in colours)
        / qfact(r, q)
        * sum(
            (-1) ** v
            * q ** comb(v, 2)
            / qfact(v, q)
            / prod(qfact(n - v, q) for n in sizes)
            for v in range(1 + min(sizes))
        )
    )


def dimensions(images, p):
    span = {(0,) * len(images[0])}
    result = 0
    for v in images:
        if v in span:
            continue
        span = {
            tuple((a + k * b) % p for a, b in zip(u, v)) for u in span for k in range(p)
        }
        result += 1
    assert len(span) == p**result
    return result


def compose(colours, p):
    """Enumerate all matrices. Count products without using any rank transition law."""
    n = colours[0]
    start = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    distribution = Counter({start: 1})
    for src, dest in pairwise(colours):
        following = Counter()
        for matrix in product(product(range(p), repeat=src), repeat=dest):
            for vectors, count in distribution.items():
                key = tuple(
                    tuple(sum(x * y for x, y in zip(row, v)) % p for row in matrix)
                    for v in vectors
                )
                following[key] += count
        distribution = following
    by_rank = Counter()
    for vectors, count in distribution.items():
        by_rank[dimensions(vectors, p)] += count
    total = p ** sum(a * b for a, b in pairwise(colours))
    assert sum(by_rank.values()) == total
    for r in range(min(colours) + 1):
        assert Fraction(by_rank[r], total) == predicted(colours, r, p)
    print(
        "field",
        p,
        "colour",
        colours,
        "products by rank",
        [by_rank[r] for r in range(min(colours) + 1)],
    )


if __name__ == "__main__":
    for sizes, cap in [
        ((1, 1, 1), 5),
        ((2, 2), 8),
        ((2, 2, 2), 7),
        ((1, 2, 3), 7),
        ((3, 3, 3), 8),
        ((2, 2, 2, 2), 6),
        ((3, 3, 3, 3), 6),
        ((3,) * 5, 6),
        ((2, 1, 0), 5),
    ]:
        check_kernel(sizes, cap)
    for prime, counts in [
        (2, (2, 3, 2)),
        (2, (3, 3, 2)),
        (2, (2, 2, 2, 2)),
        (2, (2, 1, 3, 2, 1)),
        (3, (2, 2, 2)),
        (3, (2, 1, 2, 2)),
        (3, (1, 2, 2, 1)),
    ]:
        compose(counts, prime)
