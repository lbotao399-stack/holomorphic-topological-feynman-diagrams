"""Independent absolute tangents, two scales and Wilson quadrant recurrences."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import comb


def tangents():
    """Scale all finite coordinates by b. The values 0 and 1 flag endpoints."""
    tests = 0
    for size in range(1, 9):
        # The two nonendpoint labels are negative letters. For an infinite path
        # label 1 also means a negative finite letter, distinct from the others.
        for word in product((0, 1, -1, 2), repeat=size):
            for infinite in (False, True):
                nodes = (0,) + word + (None if infinite else 1,)
                d = Counter()
                for j in range(size):
                    x, y, z = nodes[j : j + 3]
                    d[word[:j] + word[j + 1 :]] += int(z is not None and z != y) - int(
                        x != y
                    )
                direct = Counter()
                if word[0] == 0:
                    direct[word[1:]] += 1
                if infinite or word[-1] == 1:
                    direct[word[:-1]] -= 1
                assert not any((d[k] - direct[k]) for k in d.keys() | direct.keys())
                tests += 1
    return tests


def scales():
    """Formal expansion at any intermediate scale. 0 bounded, 1 large."""
    words = rows = 0
    for n in range(10):
        for w in product((0, 1), repeat=n):
            words += 1
            last = (w + (1,)).index(1)
            poly = Counter()
            for cut in range(last + 1):
                for p in range(cut + 1):
                    for b in range(cut, last + 1):
                        for t in range(n - b + 1):
                            # Divide out the terminal log(Z)^t, multiply by (b-p)! t!.
                            for j in range(b - cut + 1):
                                power = cut - p + j
                                poly[p, b, t, power] += (
                                    comb(b - p, cut - p)
                                    * comb(b - cut, j)
                                    * (-1) ** (b - cut)
                                )
            expected = {
                (p, b, t, 0): (-1) ** (b - p)
                for p in range(last + 1)
                for b in range(p, last + 1)
                for t in range(n - b + 1)
            }
            assert {k: v for k, v in poly.items() if v} == expected
            rows += len(expected)
    return dict(words=words, polynomial_checks=rows)


def quadrant():
    """Check the recurrence as a formal polynomial in the independent pole ratio."""

    def S(m, d):
        return Fraction(comb(2 * m - d, m - d), d) if 1 <= d <= m else 0

    checks = 0
    for m in range(1, 97):
        assert (m + 1) * comb(2 * m + 2, m + 1) == (4 * m + 2) * comb(2 * m, m)
        for d in range(1, m + 2):
            # (m+1) S_{m+1}=(4m+2) S_m+a(a-2) S'_m + binom(2m,m) a.
            assert (m + 1) * S(m + 1, d) == (4 * m + 2 - 2 * d) * S(m, d) + (d - 1) * S(
                m, d - 1
            ) + (d == 1) * comb(2 * m, m)
            checks += 1
    return dict(transitions=96, nonconstant_coefficients=checks)


def collision():
    """Cancel two phases and solve the possible linear or quadratic collisions."""
    rows = []
    for n in range(1, 8):
        M = 2**n
        moving = list(product((0, 2), range(-M, M + 1, 2)))
        fixed = list(product(range(4), range(-M + 1, M)))
        exponents = Counter()
        for i, h in moving:
            for j, l in moving:
                assert (h - l) % 2 == 0 and (i - j) % 2 == 0
                for sign in (-1, 1):
                    exponents["later", sign * (h - l)] += 1
                    exponents["root", sign * (h - l) // 2] += 1
            for j, l in fixed:
                for sign in (-1, 1):
                    exponents["fixed", sign * (h - l)] += 1
        maxima = {
            kind: max(abs(d) for t, d in exponents if t == kind)
            for kind in ("later", "root", "fixed")
        }
        assert maxima == dict(later=2 * M, root=M, fixed=2 * M - 1)
        rows.append(dict(current=M, tests=sum(exponents.values()), **maxima))
    return rows


print(
    json.dumps(
        dict(
            tangent_words=tangents(),
            two_scales=scales(),
            quadrant=quadrant(),
            collision=collision(),
        ),
        indent=2,
    )
)
