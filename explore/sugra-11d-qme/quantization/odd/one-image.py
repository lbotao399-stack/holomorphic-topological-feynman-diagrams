"""GL(4) multiplicities in one-image.md. Integer characters only."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb


def vec(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b))


def mon(q):
    return [p for p in product(range(q + 1), repeat=4) if sum(p) == q]


# Coefficients in the generating series of symmetric powers of Sym^d.
def series(d, n):
    s = [Counter() for i in range(n + 1)]
    s[0][0, 0, 0, 0] = 1
    for w in mon(d):
        for j in range(1, n + 1):
            for p, k in s[j - 1].items():
                s[j][p[0] + w[0], p[1] + w[1], p[2] + w[2], p[3] + w[3]] += k
    return s


cub = series(3, 13)
quad = series(2, 5)
for seq, m in ((cub, 20), (quad, 10)):
    for n, characters in enumerate(seq):
        assert sum(characters.values()) == comb(m + n - 1, n)


# Alternating Koszul character of the four apolarity equations.
@cache
def char(a, b, w):
    if a < 0 or b < 0:
        return 0
    d = 0
    for j in range(min(a, b, 4) + 1):
        for v in combinations(range(4), j):
            p = tuple(y - (i in v) for i, y in enumerate(w))
            for x, m in quad[b - j].items():
                d += (
                    (-1) ** j
                    * m
                    * cub[a - j][x[0] + p[0], x[1] + p[1], x[2] + p[2], x[3] + p[3]]
                )
    return d


# Weyl denominator coefficient for a dominant weight.
@cache
def mult(a, b, w):
    if b < 0 or a < 0 or sorted(w, reverse=True) != list(w):
        return 0
    assert 3 * a - 2 * b == sum(w), (a, b, w)
    return sum(
        (-1) ** sum(u > v for i, u in enumerate(p) for v in p[i + 1 :])
        * char(a, b, tuple(sorted([w[i] - i + p[i] for i in range(4)])))
        for p in permutations(range(4))
    )


# Tensor with Sym^j(W), using the horizontal-strip rule.
def mp(a, b, w, j):
    if sorted(w, reverse=True) != list(w):
        return 0
    s = 0
    for v in mon(j):
        z = vec(w, v, -1)
        if any(z[i] < w[i + 1] for i in range(3)):
            continue
        s += mult(a, b, z)
    return s


if __name__ == "__main__":
    total = 0
    print("linear_poles H0 rho H2 first_step")
    for f in (0, 1, 2):
        a = 13 - f
        b = 5 - 2 * f
        h0 = mult(a - 1, b, (7 + f, 7, 7, 5))
        rho = mult(a - 1, b - 1, (7 + f, 7, 7, 7))
        h2 = mult(a, b - 1, (7 + f, 8, 8, 8))
        print(f, h0, rho, h2, h0 - rho + h2)
        total += h0 - rho + h2
    raw = mp(10, 4, (7, 7, 7, 5), 4)
    rho = mp(10, 3, (7, 7, 7, 7), 4)
    omitted = mult(11, 4, (7, 7, 7, 4)) - mult(11, 3, (7, 7, 7, 6))
    pure = mult(10, 4, (7, 7, 7, 1)) - mult(10, 3, (7, 7, 7, 3))
    total += raw - rho + omitted - pure
    print("quartic H0 rho omitted pure upper")
    print(raw, rho, omitted, pure, raw - rho + omitted - pure)
    radial = mult(12, 4, (7, 7, 7, 7))
    assert radial == 1
    print("vector radial before_and_after_missing_coefficient")
    print(radial, 0)
    print("total upper", total)
    print("unreachable lower", 1516 - total)
    assert total == 226
