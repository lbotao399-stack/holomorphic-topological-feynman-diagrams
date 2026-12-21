"""Integrated GL(5) multiplicities for R (even) and the shifted four-form (odd)."""

from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb

DIM = 5
PERM = list(permutations(range(DIM)))
SIGNS = [(-1) ** sum(i > j for i, j in combinations(p, 2)) for p in PERM]


def ordered(x):
    return tuple(sorted(x, reverse=True))


@cache
def terms(width, degree):
    """Weights of the closed-form hooks with first row <= width."""
    output = []
    for derivatives in range(width):
        for slots in combinations_with_replacement(range(DIM), degree + derivatives):
            # Below the first box choose distinct labels other than the minimum.
            mul = comb(len(set(slots)) - 1, degree - 1)
            if mul:
                output.append((tuple(slots.count(i) for i in range(DIM)), mul))
    return tuple(output)


@cache
def weight(width, degree, count, w):
    """Newton recurrence for Sym^count of two-forms or exterior powers of four-forms."""
    if count == 0:
        return int(not any(w))
    total = sum(w)
    if total < count * degree or total > count * (degree + width - 1):
        return 0
    acc = 0
    for j in range(1, count + 1):
        sign = 1 if degree == 2 or j % 2 else -1
        for z, multiplicity in terms(width, degree):
            if j * sum(z) > total - (count - j) * degree:
                break
            y = tuple(a - j * b for a, b in zip(w, z))
            if min(y) >= 0:
                acc += (
                    sign * multiplicity * weight(width, degree, count - j, ordered(y))
                )
    assert acc >= 0 and not acc % count
    return acc // count


@cache
def highest(width, degree, count, shape):
    """Coefficient of the indicated highest weight by the Weyl denominator."""
    total = 0
    for p, sign in zip(PERM, SIGNS, strict=True):
        w = tuple(a + b - i for i, (a, b) in enumerate(zip(shape, p, strict=True)))
        if min(w) >= 0:
            total += sign * weight(width, degree, count, ordered(w))
    assert total >= 0
    return total


def counts(width, r, m):
    """Pair the two powers with the complementary shape and a vertical strip."""
    output = [0] * (DIM + 1)
    for lam in combinations_with_replacement(range(width + 1), DIM):
        if (
            sum(lam) < 4 * m
            or sum(lam) > m * (width + 3)
            or sum(lam) > DIM * width - 2 * r
        ):
            continue
        y = highest(width, 4, m, lam[::-1])
        if not y:
            continue
        # lam is weakly increasing, so width - lam is the dual in the rectangle.
        for slot in product((0, 1), repeat=DIM):
            a = tuple(width - x - j for x, j in zip(lam, slot, strict=True))
            if min(a) < 0 or ordered(a) != a:
                continue
            output[sum(slot)] += y * highest(width, 2, r, a)
    return tuple(output)


def sectors(width, length):
    for m in range(length // 3 + 1):
        # Exchange requires an even number of difference currents.
        if (length - 3 * m) % 4 == 0:
            r = (length - 3 * m) // 2
            data = counts(width, r, m)
            yield (r, m), data, sum((-1) ** h * v for h, v in enumerate(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(
        "determinant power, length, (two-forms, four-forms), Koszul degrees 0..5, quotient"
    )
    for n, expected in [(2, (0, 0)), (3, (1, 2)), (4, (1, 5))]:
        for length, dimension in enumerate(expected, 2 * n + 3):
            total = 0
            for fields, values, size in sectors(n, length):
                assert size >= 0
                total += size
                print(n, length, fields, values, size)
            assert total == dimension
