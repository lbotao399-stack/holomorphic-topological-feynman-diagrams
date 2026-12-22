"""Exact right-string reduction and local singleton cohomology in bundle.md."""

from itertools import combinations
from math import comb, factorial

from sympy import Matrix, discriminant, resultant, symbols


def right_strings():
    # Multiplying the proposed lift by (2a)! makes all tests integral.
    physical = excess = 0
    for a in range(37):
        source = {j: 9 - a + j for j in range(2 * a + 1) if 9 - a + j >= 0}
        target = {j: 8 - a + j for j in range(2 * a + 1) if 8 - a + j >= 0}
        assert set(target) - {0} == {j + 1 for j in source if j < 2 * a}
        assert (0 in target) == (a <= 8)
        output = {}
        for j, p in source.items():
            # At each target all terms carry the same power of the cap.
            assert p - (9 + a) == j - 2 * a
            coefficient = (-1) ** j * factorial(j)
            if p:
                output[j] = output.get(j, 0) + coefficient
            if j < 2 * a:
                output[j + 1] = output.get(j + 1, 0) + (j + 1) * coefficient
        assert {j: x for j, x in output.items() if x} == ({0: 1} if a <= 8 else {})
        for b in range(9 + a + 1):
            if a + b <= 8:
                physical += 1
                u, v = 8 - a + b, 8 - a - b
                assert (17 - v, 17 - u) == (9 + a + b, 9 + a - b)
                assert 17 - u - v == 2 * a + 1
            else:
                excess += 1
                assert 9 + a + b >= 18
    print("right strings 0..36, first-relation shapes", physical, "extra", excess)


def axes():
    # Suppress the nonzero scalar i on the second axis.
    s, t = symbols("s t")
    forms = (s**2 - t**2, s**2 + t**2, 2 * s * t)
    signs = Matrix([[-1, -1, 1, 1], [-1, 1, -1, 1], [-1, 1, 1, -1]])
    assert signs * signs.T == 4 * Matrix.eye(3)
    assert abs(signs[:, :3].det()) == 4
    assert (
        Matrix([[f.coeff(m) for m in (s**2, s * t, t**2)] for f in forms]).rank() == 3
    )
    for x, y in ((s, t), (t, s)):
        affine = [f.subs(y, 1) for f in forms]
        assert all(discriminant(f, x) for f in affine)
        assert all(resultant(f, g, x) for f, g in combinations(affine, 2))
    print("three axes, six distinct simple zeros")


def hooks():
    # Compare ranks from the ordinary Koszul string with hook dimensions.
    count = 0
    for degree in range(1, 46):
        rank = 0
        for n in range(min(degree, 5) + 1):
            order = degree - n
            hook = [order + 1] + [1] * (n - 1) + [0] * (5 - n)
            if n:
                numerator = denominator = 1
                for i, j in combinations(range(5), 2):
                    numerator *= hook[i] - hook[j] + j - i
                    denominator *= j - i
                assert rank * denominator == numerator
                count += 1
            else:
                assert rank == 0
            rank = comb(5, n) * comb(order + 4, 4) - rank
        assert rank == 0
    print("local positive-degree hooks", count, "largest order in rectangle", 9 - 1)


if __name__ == "__main__":
    right_strings()
    axes()
    hooks()
