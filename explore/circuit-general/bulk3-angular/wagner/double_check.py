"""Compare every allowed block at first paired sum -1 with the archived order."""

from collections import Counter
from hashlib import sha256
import json
import blocks
from itertools import product
from math import prod, comb, factorial
from functools import cache
from moments import COEFFICIENTS, pair


def guard(module, minimum=-1):
    data = Counter()
    code = sha256()

    def add(obj):
        code.update((repr(obj) + "\n").encode())

    for h in range(1, 8):
        for i in range(1, 16 - h):
            for j in range(1, 16 - h):
                k = 32 - 2 * h - minimum - i - j
                if not 1 <= k <= 15 - h:
                    continue
                n = (minimum, i, j, k)
                stage = module.phase(True, n)
                coords = list(module.keys(True, h, n))
                add((h, n, stage, coords))
                data["blocks"] += 1
                data["coordinates"] += len(coords)
                for with_boundary in ((True, False) if h == 2 else (False,)):
                    active, rows = module.rows(True, h, n, with_boundary)
                    add((active, rows))
                    data["rows"] += len(rows)
                if h == 1:
                    d = (3, 3, 2, 1, 0, 0)
                    options = list(module.options(True, n, d))
                    add(options)
                    data["options"] += len(options)
                    for a in options:
                        eqs = module.condensed(True, n, d, a, stage)
                        add(eqs)
                        data["lift_rows"] += len(eqs or ())
                module.rows.cache_clear()
    return dict(**data, sha256=code.hexdigest())


def average():
    """Use 30 signed coordinate directions in the 15-dimensional normal space."""
    cases = 0
    points = [(x, y) for x in range(3) for y in range(1, 4 - x)]

    def distances(p, r):
        return (p * p + r * r, (p - 1) ** 2 + r * r, 1)

    def monomial(a, u):
        return prod(x**i for x, i in zip(a, u))

    for m, rows in enumerate(COEFFICIENTS):
        assert all(sum(u) == sum(v) == m for u, v, _ in rows)
        for (p, r), (q, s) in product(points, repeat=2):
            a, b = distances(p, r), distances(q, s)
            value = sum(c * monomial(a, u) * monomial(b, v) for u, v, c in rows)
            direction = sum(
                ((p - q) ** 2 + r * r + s * s - 2 * r * s * sign * (axis == 0)) ** m
                for axis in range(15)
                for sign in (1, -1)
            )
            assert 30 * value == direction
            cases += 1
    return dict(cases=cases, coefficients=[len(t) for t in COEFFICIENTS])


def gaussian():
    """Independent negative-link integration by Schwinger parameters."""
    gamma = lambda x: factorial(x - 1)

    @cache
    def integral(a, p, k):
        i, j, _ = a
        x = 8 - i + p + k
        y = 8 - j + p
        return blocks.Q(
            gamma(i + j - 8 - p) * gamma(x) * gamma(y),
            gamma(i) * gamma(j) * gamma(x + y),
        )

    counts = []
    for m, coeff in enumerate(((1,), (1, 8), (1, 18, 72))):
        triples = [a for a in product(range(2, 8), repeat=3) if sum(a) == 16 + m]
        for a, b in product(triples, repeat=2):
            val = 0
            for t, w in enumerate(coeff):
                d = 2 * (m - t)
                for p, k in product(range(t + 1), range(d + 1)):
                    val += (
                        w
                        * comb(t, p)
                        * comb(d, k)
                        * (-1) ** k
                        * integral(a, p, k)
                        * integral(b, t - p, d - k)
                    )
            assert pair(a, b, -m) == {0: val}
        counts.append(len(triples) ** 2)
    return counts


if __name__ == "__main__":
    result = dict(
        minus_one=guard(blocks),
        minus_two=guard(blocks, -2),
        angular=average(),
        gaussian=gaussian(),
    )
    assert (
        result["minus_one"]["sha256"]
        == "96ac62d756b2ac2e2e6080db349a46d81e0f68b095eadb5da9c095bf97939ec2"
    )
    print(json.dumps(result, sort_keys=True, indent=2))
