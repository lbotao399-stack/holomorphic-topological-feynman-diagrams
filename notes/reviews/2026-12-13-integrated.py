"""Dual triangle on relative ghost polynomials. No graph imports."""

from fractions import Fraction
from math import factorial, comb
import json

axes = [(1, 0), (0, 1)]


def add(u, v, s=1):
    return (u[0] + s * v[0], u[1] + s * v[1])


def fact(a):
    return factorial(a[0]) * factorial(a[1])


def dual(a, b, c):
    if add(a, (1, 1)) != add(b, c) or min(a) < 0:
        return Fraction(0)
    return Fraction(
        (-1) ** sum(a)
        * fact(a)
        * factorial(sum(b) - 1)
        * factorial(sum(c) - 1)
        * (b[0] * c[1] - b[1] * c[0]),
        factorial(sum(a) + 2),
    )


def expand(a, b, c):
    total = 0
    for sign, i, j in [(1, 0, 1), (-1, 1, 0)]:
        z = add(b, axes[i], -1)
        w = add(c, axes[j], -1)
        if min(z + w) < 0 or add(z, w) != a:
            continue
        total += (
            sign
            * comb(a[0], z[0])
            * comb(a[1], z[1])
            * Fraction(factorial(sum(z)) * factorial(sum(w)), factorial(sum(a) + 2))
        )
    return total * fact(b) * fact(c) * (-1) ** sum(a)


def tests(limit=15):
    count = seen = 0
    for m in range(1, limit + 1):
        for n in range(1, limit + 1):
            for i in range(m + 1):
                b = (i, m - i)
                for j in range(n + 1):
                    c = (j, n - j)
                    a = add(add(b, c), (1, 1), -1)
                    if min(a) >= 0:
                        assert expand(a, b, c) == dual(a, b, c)
                        seen += 1
                    for k in range(2):
                        u = add(a, axes[k])
                        if min(u) < 0:
                            continue
                        d = u[k] * dual(a, b, c)
                        p = dual(u, add(b, axes[k]), c)
                        q = dual(u, b, add(c, axes[k]))
                        assert d + p + q == 0
                        count += 1
    z = (0, 0)
    r = dual(z, *axes) - dual(z, *reversed(axes))
    assert r == 1
    return {
        "per_ghost_degree": limit,
        "coefficients": seen,
        "derivatives": count,
        "determinant": str(r),
    }


if __name__ == "__main__":
    print(json.dumps(tests(), sort_keys=True, indent=2))
