"""Independent compact radial brackets and current-mode central terms.

The radial coordinate is r^2 on each complex plane. The piecewise polynomial
cutoffs used in this replay are at least C^3 so all integrations are classical.
The proof by Stokes applies to arbitrary smooth compact radial cutoffs.
"""

from fractions import Fraction as F
from itertools import product
from math import comb


def cutoff(lo, hi, k):
    # 1 - int_0^t u^k(1-u)^k du / int_0^1 u^k(1-u)^k du
    assert 0 < lo < hi and k >= 3
    degree = 2 * k + 1
    coef = [F(1)] + [F(0)] * degree
    inverse = degree * comb(2 * k, k)
    for j in range(k + 1):
        n = k + j + 1
        scale = F(-inverse * (-1) ** j * comb(k, j), n * (hi - lo) ** n)
        for d in range(n + 1):
            coef[d] += scale * comb(n, d) * (-lo) ** (n - d)
    assert sum(c * lo**i for i, c in enumerate(coef)) == 1
    assert sum(c * hi**i for i, c in enumerate(coef)) == 0
    return lo, hi, coef


def residue(a, b):
    # (2 pi i)^(-1) int dz wedge b dbar(a) / z = -int b a' d(r^2)
    lo, hi, co = a
    first, last, other = b
    right = min(hi, first)
    value = (
        sum(c * (lo**i - right**i) for i, c in enumerate(co)) if lo < right else F(0)
    )
    left, right = max(lo, first), min(hi, last)
    if left < right:
        for i, u in enumerate(co[1:], 1):
            for j, v in enumerate(other):
                value += i * u * v * F(left ** (i + j) - right ** (i + j), i + j)
    return value


def compact():
    raw = [cutoff(*x) for x in [(1, 2, 3), (4, 6, 4), (1, 5, 5), (3, 8, 3), (2, 6, 6)]]
    tests = list(product(range(len(raw)), repeat=2))
    pairs = {(i, j): residue(raw[i], raw[j]) for i, j in tests}
    assert pairs[0, 1] == 1 and pairs[1, 0] == 0
    assert all(pairs[i, j] + pairs[j, i] == 1 for i, j in tests)
    unique = set()
    for (i, j), (k, l) in product(tests, repeat=2):
        spin = pairs[i, j] * pairs[k, l] + pairs[j, i] * pairs[l, k]
        tensor = pairs[i, j] * pairs[l, k] + pairs[j, i] * pairs[k, l]
        assert spin + tensor == 1
        unique.add((spin, tensor))
    assert {(1, 0), (0, 1), (F(1, 2), F(1, 2))} <= unique
    print(
        "radial pairs",
        len(tests) ** 2,
        "distinct channel splits",
        len(unique),
        "total 1",
    )
    for i, j, k, l in [(0, 0, 0, 0), (0, 1, 0, 1), (0, 1, 1, 0), (2, 3, 0, 1)]:
        spin = pairs[i, j] * pairs[k, l] + pairs[j, i] * pairs[l, k]
        print("spin", spin, "tensor", 1 - spin)


def modes():
    # J_m annihilate the vacuum for m>=0. Strip lambda^2/kappa as a parameter.
    # Only m=2,... give a nonzero vacuum central term.
    for m in range(2, 100):
        free = F(sum(j * (m - j) for j in range(1, m)), 2)
        derivative = 4 * (m + 1) * (1 - m) * m
        assert free == F(m**3 - m, 12) and derivative == -48 * free
    print("Virasoro modes 2..99: c = 1 - 48 (x+y)^2 lambda^2/kappa")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    compact()
    modes()
