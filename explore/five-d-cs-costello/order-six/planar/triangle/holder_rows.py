"""Exact mixed-dimension checks of real powers of the normalized row integral."""

from fractions import Fraction as Q
from math import comb
import json


def normalized(a, b, x, y, z):
    """Cut x*u + y*v <= z in [0,1]^2. Integrate first in v."""
    lo = max(Q(0), min(Q(1), (z - y) / x))
    hi = min(Q(1), z / x)
    mass = lo**a
    for i in range(b + 1):
        mass += (
            Q(a * comb(b, i), a + i)
            * z ** (b - i)
            * (-x) ** i
            * (hi ** (a + i) - lo ** (a + i))
            / y**b
        )
    return mass * comb(a + b, b)


def run():
    # Each block of total weight a can consist of more than a positive shares.
    powers = [Q(2, 3), Q(4, 3), Q(5, 3), Q(2), Q(7, 3)]
    counts = [0, 0]
    tight = None
    witness = None
    for x, y in [(1, 1), (2, 3), (5, 2), (7, 5)]:
        for j in range(1, 2 * (x + y) + 2):
            z = Q(j, 2)
            for a, b in [(3, 3), (3, 6), (6, 3), (6, 9), (9, 9)]:

                def value(a, b):
                    v = normalized(a, b, x, y, z)
                    assert v == normalized(b, a, y, x, z) and v > 0
                    return v

                base = value(a, b)
                for t in powers:
                    c, d = t * a, t * b
                    assert c.denominator == d.denominator == 1
                    ratio = value(int(c), int(d)) ** t.denominator / base**t.numerator
                    if t < 1:
                        ratio = 1 / ratio
                    eq = z <= min(x, y)
                    assert ratio == 1 if eq else ratio > 1
                    counts[int(eq)] += 1
                    if not eq and (tight is None or ratio < tight):
                        tight = ratio
                        witness = [a, b, x, y, str(z), str(t)]
    return dict(
        checks=sum(counts),
        strict=counts[0],
        equal=counts[1],
        least_strict_ratio=str(tight),
        parameters=witness,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
