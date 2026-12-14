"""Exact chord and variation tests for products of two shares."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from random import Random
import json

from holder_rows import normalized

S = 10**18


def hull(points):
    def chain(ps):
        out = []
        for x, y in ps:
            while len(out) >= 2:
                (a, b), (c, d) = out[-2:]
                if (c - a) * (y - b) > (d - b) * (x - a):
                    break
                out.pop()
            out.append((x, y))
        return out[:-1]

    v = sorted(set(points))
    return chain(v) + chain(reversed(v))


def segment(P, T, r, s):
    # h^2 = x^r y^s. The critical fraction is rational.
    x, y = P
    u, v = T[0] - x, T[1] - y
    if u * v < 0:
        t = Q(-r * u * y - s * v * x, (r + s) * u * v)
        if 0 < t < 1:
            yield (x + t * u) ** r * (y + t * v) ** s
    yield Q(T[0] ** r * T[1] ** s)


def variation(poly, r, s):
    vals = [z for p, q in zip(poly[-1:] + poly[:-1], poly) for z in segment(p, q, r, s)]
    roots = [isqrt(v.numerator * S * S // v.denominator) for v in vals]
    total = sum(max(0, y - x) for x, y in zip(roots[-1:] + roots[:-1], roots))
    assert total + len(roots) < 2 * max(roots)
    return Q(total - len(roots), max(roots) + 1)


def run():
    rng = Random(23751)
    cases = 0
    for _ in range(500):
        poly = hull([(rng.randrange(1, 250), rng.randrange(1, 250)) for j in range(14)])
        assert len(poly) >= 3
        for r, s in product((1, 2), (1, 2, 3, 6, 11, 28)):
            variation(poly, r, s)
            cases += 1
    # The two sides approach x+y=1, scaled by 10^8.
    n = 10**8
    poly = hull([(2, n - 2), (n - 2, 2), (3, n - 1), (n - 1, 3)])
    near = variation(poly, 1, 2)
    assert near > Q(1999, 1000)

    # Exponent vectors need not be parallel.
    mixed = strict = 0
    for x, y in [(2, 1), (3, 2), (3, 4)]:
        for h in range(1, 2 * (x + y) + 1):
            z = Q(h, 2)

            def Z(a, b):
                return normalized(a, b, x, y, z)

            for (a, b), (c, d) in combinations(product(range(1, 5), repeat=2), 2):
                if a * d == b * c:
                    continue
                ratio = Z(a + c, b + d) / (Z(a, b) * Z(c, d))
                assert ratio >= 1 and (ratio == 1) == (z <= min(x, y))
                mixed += 1
                strict += int(ratio > 1)
    return dict(
        polygons=cases, lower_on_thin_rectangle=str(near), mixed=mixed, strict=strict
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
