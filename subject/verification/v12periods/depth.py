"""Check the only primitive combinations needed under the master-depth inputs."""

from fractions import Fraction as F
from math import prod


def weight(n, a, b):
    def polynomial(a, b):
        return (
            (-1) ** n * ((1 + a + b) ** n - a**n - b**n)
            + (1 + a) ** n
            + (1 + b) ** n
            - (2 + a + b) ** n
        )

    return F(polynomial(a, b) - polynomial(0, 0), n)


def rational_part(m, x, t):
    if m > 0:
        return prod(j + x * t for j in range(1, m))
    return F(1) / prod(j + x * t for j in range(m, 1))


def primitive(i, a, j, b, t):
    factors = (
        ((i + j - 2, 1 + a + b), (2 - i, -1 - a), (2 - j, -1 - b)),
        ((i, a), (j, b), (4 - i - j, -2 - a - b)),
    )
    num, den = [prod(rational_part(m, x, t) for m, x in terms) for terms in factors]
    return (1 - 2 * t) * num / (t * t * den)


def n2(t):
    d = 4 - 2 * t
    return (
        -16 * (2 * d - 7) * (d - 3) ** 2 / (d - 4) ** 3,
        (3 * d - 8) * (3 * d - 10) * (d - 3) / (d - 4) ** 3,
        10 * (3 * d - 8) * (3 * d - 10) * (2 * d - 5) * (2 * d - 7) / (d - 4) ** 4,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    args = [(0, 2, 1, 0), (0, 1, 1, 0), (0, 1, 0, 1)]
    target = (-F(2, 3), F(1, 4), F(5, 12))
    # Sixteen distinct regular points suffice after clearing the linear factors.
    for j in range(7, 23):
        t = F(1, j)
        row = tuple(
            primitive(*arg, t) * c * t**5 / (1 - 2 * t) ** 2
            for arg, c in zip(args, n2(t), strict=True)
        )
        assert row == target
    print("N2 rational multipliers", *map(str, target), "16 points")
    for n in range(2, 6):
        v = tuple(weight(n, a, b) for i, a, j, b in args)
        total = sum(c * x for c, x in zip(target, v, strict=True))
        print("weight", n, *map(str, v), "contraction", total)
        assert total == (20 if n == 5 else 0)
        if n == 2:
            assert not any(v)
        if n == 4:
            assert all(
                2 * weight(4, a, b) == 3 * weight(3, a, b) for i, a, j, b in args
            )
    print("PASS")
