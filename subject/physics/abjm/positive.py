"""Equal positive levels. Direct finite-rank Haar check and saturated-gap sums."""

from collections import Counter
from itertools import product

from unequal import clean, energy, flux, integrate, symmetric


def direct(N, g, A, B):
    # The required net A flow is g. Subtract g/2 from all exponents.
    cap = 2 + max(N + g, 2 * g)
    total = Counter()
    hits = []
    attempts = 0
    # The gap sum dominates g times the sum of the flux squares.
    # With i and j units of flux of the opposite sign, the l1 norm is 2+2i+2j.
    for i in range(cap // (2 * g)):
        for j in range(cap // (2 * g) - i):
            for u, v in product(flux(1, i, N), flux(-1, j + 1, N)):
                base = energy(u, v)
                assert base >= 0
                if base + g * sum(m * m for m in u + v) > cap:
                    continue
                attempts += 1
                # Second level is +g. The last signed argument is its negative.
                value = integrate(u, v, g, -g, cap - base, A, B)
                if value:
                    hits.append((u, v))
                    total.update({w + base: c for w, c in value.items()})
    pure = ((0,) * (N - 1) + (1,), (-1,) + (0,) * (N - 1))
    assert all(row == pure for row in hits)
    return cap, clean(total), attempts


def expected(N, g, A, B):
    if N >= g:
        return symmetric(A, N) * symmetric(B, N - g)
    if N == 1:
        return symmetric(A, g)
    return symmetric(A, N) * symmetric(A, g - N) + (
        symmetric(A, N - 3) * symmetric(A, g - N - 1) if N >= 3 else 0
    )


def minimal_gap(N, g, A):
    """Enumerate direct, two mixed and all-zero scalar arrows in saturated flow."""
    out = 0
    for t in range(min(N, g + 1)):
        for b, e in product(range(min(3, N - t)), repeat=2):
            a = g - t - b - e
            if a < 0:
                continue
            out += (
                (-1) ** (b + e)
                * symmetric(A, t)
                * symmetric(A, a)
                * (1, A, 1)[b]
                * (1, A, 1)[e]
            )
    return out


def test():
    count = 0
    for N, g, A in product(range(1, 26), range(1, 32), range(-2, 5)):
        value = minimal_gap(N, g, A)
        assert value == (expected(N, g, A, 0) if N <= g else 0), (N, g, A, value)
        count += 1
    print("Saturated-gap identities", count)
    checks = attempts = 0
    for N in range(1, 5):
        for g in range(1, 7):
            for A, B in ((2, 2), (3, 4), (0, 1), (-2, 3)):
                cap, actual, rows = direct(N, g, A, B)
                assert actual == clean({cap: expected(N, g, A, B)}), (
                    N,
                    g,
                    A,
                    B,
                    actual,
                )
                attempts += rows
                checks += 1
                if (A, B) == (2, 2):
                    print(
                        "N g",
                        N,
                        g,
                        "first exponent times two",
                        2 * cap + g,
                        "coefficient",
                        actual[cap],
                    )
    cap, value, rows = direct(5, 1, 2, 2)
    assert cap == 8 and value == {8: 30} and rows == 6
    print(
        "Rank five, level one, first exponent times two",
        2 * cap + 1,
        "coefficient",
        value[cap],
        "Weyl pairs",
        rows,
    )
    print("Exact two-node integrations", checks + 1, "Weyl pairs", attempts + rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    test()
