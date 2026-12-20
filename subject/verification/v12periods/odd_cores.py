"""Odd-dimensional stars. Positive half-Gaussian differentiation and cutoff corners."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod

from integer_cores import K33, PRISM, converges, det_inverse
from radial import gamma


def generalized(n, k):
    return prod(n - j for j in range(k)) // factorial(k)


@cache
def beta(a, b):
    # Constant coefficient between delta and 1 - delta.
    if a < 0 and b < 0:
        return beta(a + 1, b) + beta(a, b + 1)
    if b < 0:
        a, b = b, a
    return sum(
        F((-1) ** j * comb(b, j), a + j + 1) for j in range(b + 1) if a + j != -1
    )


def two(a, b):
    # Return the coefficients of 1 and pi^2.
    if a == b == -1:
        return F(0), F(1, 6)
    if b == -1:
        a, b = b, a
    j = -b - 2
    corner = F((-1) ** j * generalized(a, j), j + 1) if j >= 0 else F(0)
    return (beta(a, 0) - beta(a, b + 1) - corner) / (b + 1), F(0)


def combine(items):
    total = [F(0), F(0)]
    for c, pair in items:
        for j, v in enumerate(pair):
            total[j] += c * v
    return tuple(total)


@cache
def moment(powers):
    a, b, c = sorted(powers)
    if c < 0:
        return combine(
            (F(1, 2), moment(tuple(u + (i == j) for j, u in enumerate(powers))))
            for i in range(3)
        )
    return combine(
        (
            comb(c, i) * comb(c - i, j) * (-1) ** (i + j) * 2 ** (c - i - j),
            two(a + i, b + j),
        )
        for i in range(c + 1)
        for j in range(c + 1 - i)
    )


@cache
def density(powers, h):
    return combine(
        (
            prod((-1) ** k * comb(h, k) for k in shift),
            moment(tuple(u + k + 1 for u, k in zip(powers, shift, strict=True))),
        )
        for shift in product(range(h + 1), repeat=3)
    )


def gaussian(nu):
    # Coefficients of a^i v^j after factoring sqrt(pi) exp(-av).
    assert nu.denominator == 2
    terms = {(-1, 0): F(1)}
    while nu > F(1, 2):
        new = Counter()
        for (i, j), c in terms.items():
            if i:
                new[i - 2, j] -= i * c / 2
            new[i - 1, j + 1] += c / 2
        terms = new
        nu -= 1
    while nu < F(1, 2):
        new = Counter()
        for (i, j), c in terms.items():
            if j:
                new[i, j - 2] -= 2 * j * c
            new[i + 1, j - 1] += 2 * c
        terms = new
        nu += 1
    assert all(c > 0 for c in terms.values())
    return terms


@cache
def star(q, powers):
    b = 2 * q - sum(powers)
    m = max(0, int(-b // 1) + 1)
    b += m
    assert b > 0
    out = Counter()
    for i in range(m + 1):
        for j in range(m - i + 1):
            shift = (i, j, m - i - j)
            g = [
                gaussian(sum(powers) - p - q - k)
                for p, k in zip(powers, shift, strict=True)
            ]
            coeff = (
                F(2) ** int(1 - 2 * b)
                * factorial(m)
                / prod(factorial(k) for k in shift)
                / gamma(b)
            )
            for choices in product(*(list(t.items()) for t in g)):
                exponents = tuple(pair[0] for pair, c in choices)
                d = int(2 * b) + sum(pair[1] for pair, c in choices)
                assert d > 0
                out[exponents, -d] += (
                    coeff * factorial(d - 1) * prod(c for pair, c in choices)
                )
    return out


def value(edges, w, q=F(7, 2)):
    assert converges(edges, q, w)
    h = int(q - F(3, 2))
    outer = F(2) ** (2 + 2 * h) / gamma(q) / gamma(q - F(1, 2))
    if edges == PRISM:
        stars = (w[:3], w[3:6])
        direct = tuple(reversed(w[6:]))
        outer *= prod(gamma(t) for t in direct)
    else:
        assert edges == K33
        stars = [tuple(q - t for t in w[j::3]) for j in range(3)]
        direct = (0, 0, 0)
    terms = {(tuple(-2 * t for t in direct), 0): outer}
    for powers in stars:
        next_terms = Counter()
        for (u, r), coef in terms.items():
            for (v, s), t in star(q, powers).items():
                exponents = tuple(x + y for x, y in zip(u, v, strict=True))
                next_terms[exponents, r + s] += coef * t
        terms = next_terms
    assert all(sum(e) + s == -4 * q for e, s in terms)
    return combine(
        (c * F(2) ** s, density(tuple(sorted(e)), h)) for (e, s), c in terms.items()
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for name, edges, words, expected in (
        (
            "prism",
            PRISM,
            ("112112123", "112112213"),
            ("-187/54", "509/1440", "4/27", "-1/80"),
        ),
        (
            "K33",
            K33,
            ("111113132", "111113222"),
            ("1037/405", "-55/216", "-937/810", "16/135"),
        ),
    ):
        rows = [value(edges, tuple(map(int, w))) for w in words]
        print(
            name,
            *(" ".join(map(str, row)) for row in rows),
            "det",
            det_inverse(rows)[0],
        )
        assert rows[0] + rows[1] == tuple(map(F, expected))
    print("PASS")
