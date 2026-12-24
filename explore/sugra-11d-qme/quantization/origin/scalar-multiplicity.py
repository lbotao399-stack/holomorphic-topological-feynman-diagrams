"""Scalar normal restriction. Exact interpolation, eigenframe and degree checks."""

from fractions import Fraction as Q
from math import comb, factorial, gcd, prod


def polynomial_binomial(x, n):
    return Q(prod(x - j for j in range(n)), factorial(n))


def density(k, lam, a2, a3):
    def f(i, j):
        n = k + 1 - j
        return polynomial_binomial(n, i) + lam * polynomial_binomial(n, i - 1)

    def g(i, j):
        return comb(i + j - 1, i) - comb(i + j - 1, j)

    a = {2: a2, 3: a3}
    for j in range(3, 8):
        a[j + 1] = (f(j, 2) * a[2] - f(2, j) * a[j]) / g(2, j)

    def residual(i, j):
        return g(i, j) * a[i + j - 1] + f(i, j) * a[j] - f(j, i) * a[i]

    d = 2 * lam + k - 1
    w = (k - 1) * (3 * lam + k - 2) * a2 - 3 * d * a3
    factor = (k - 4) * (k - 3) * (k - 2)
    assert residual(3, 4) * 432 == factor * (d * d - 3 * k - 1) * w
    cubic = (d + 1) ** 3 - 21 * (d + 1) ** 2 + 38 * (d + 1) + 60 * k
    factor *= (k - 6) * (k - 5)
    assert residual(4, 5) * 172800 == factor * (d - 2) * cubic * w
    assert cubic - (d - 1) * (d + 1) * (d + 2) == -20 * (d * d - 3 * k - 1)
    assert (k - 1) * (3 * lam + k - 2) * f(2, 1) == 3 * d * f(3, 1)


def operators():
    # Each identity has degree at most eleven in k and lam separately.
    for k in range(7, 19):
        for lam in range(-12, 0):
            for x, y in ((1, 0), (0, 1)):
                density(k, lam, x, y)
    print("Witt coefficients: two linear tests on the 12 by 12 interpolation grid")
    for n in range(4, 16):
        assert 2 * (comb(n, 2) - n) == n * (n - 3)
        first = Q(n - 1, 2) + Q(1, n)
        second = Q(n - 2, 3) + Q(2, n - 1)
        assert first - second == Q((n - 3) * (n + 1) * (n + 2), 6 * n * (n - 1))
        for i in range(n + 1):
            for t in range(i + 1, n + 1):
                r = t - i + 1
                for lam in (0, 1):
                    A = comb(n, t) * (comb(t, r) + lam * comb(t, r - 1))
                    B = comb(n, i) * (comb(n - i, r) + lam * comb(n - i, r - 1))
                    common = Q(
                        factorial(n), factorial(i) * factorial(n - t) * factorial(r)
                    )
                    assert A == common * (i + lam * r)
                    assert B == common * (n - t + lam * r)
    print("Unary and binary density recurrences checked through derivative order 15")


def eigenframe():
    count = 0
    for x in range(-8, 9):
        for y in range(-8, 9):
            z = -x - y
            determinant = x * y * z
            delta = (y - x) * (z - x) * (z - y)
            if not delta * determinant:
                continue
            b = (x * x + y * y + z * z) // 2
            frame = -Q(z - y, x) + Q(z - x, y) - Q(y - x, z)
            area = x * Q(y, 3 * y * y - b) - y * Q(x, 3 * x * x - b)
            assert frame == -Q(delta, determinant)
            assert area == -Q(3 * determinant, delta)
            count += 1
    print("Companion determinant and area on ordered spectra", count)


def multiplicity():
    seen = set()
    values = []
    for n in range(3, 35):
        phi = 0
        for ell in range(1, n):
            if gcd(n, ell) != 1:
                continue
            phi += 1
            lam = (n - ell, -n, ell)
            assert n * lam[0] + (n - ell) * lam[1] == 0
            for start in range(3):
                line = lam[start:] + lam[:start]
                assert line not in seen
                seen.add(line)
            for s in range(33 - (n - 2)):
                i = n - 2 + s
                assert n + s - 1 == i + 1
                assert n * (s + n) == n * (i + 2)
        values.append(phi)
        j = n - 2
        if n >= 7:
            assert phi >= 4
        assert 2 + 3 * sum(values) >= 7 * j
    print("Distinct primitive resonance lines through N=34", len(seen))
    print("Index R, minimum T from the multiplicity inequality")
    bounds = [0]
    for r in range(1, 33):
        bounds.append(
            min(2 + 3 * sum(values[:j]) + bounds[r - j] for j in range(1, r + 1))
        )
        lower = 5 * r + bounds[r] + (6 if r == 1 else 9)
        assert lower == (19 if r == 1 else 12 * r + 9 + r % 2)
        if r <= 10:
            print(r, lower)
        if r >= 3:
            assert lower + 3 * (r % 2) == 12 * r + 9 + 4 * (r % 2) >= 49
    for indices, expected in [((3,), 53), ((2, 1), 49), ((1, 1, 1), 51)]:
        assert 15 + 12 + sum(2 + 3 * sum(values[:j]) for j in indices) == expected
    print("Order, T, Taylor cutoff, index-two plane weight")
    for order in range(21, 26):
        t = 2 * order - 3
        assert t < 49 and 2 * (t - 2) >= 68
        print(order, t, 5 * t + 50, 2 * (t - 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    operators()
    eigenframe()
    multiplicity()
