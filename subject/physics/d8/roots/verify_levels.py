"""Exact checks of the level, separated blocks, wall jump, and RR phase."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from random import Random

import sympy as sp

from cartan import plane_anomaly


def double_trace():
    """All coefficient equations from a first-principles binary polarization."""
    a, b, c = sp.symbols("a b c")
    # derivative divided by 5, read as coefficients on Sym^4
    w = [b / 5, -c / 10, c / 10, -b / 5, a]
    equations = []
    for r, s, t in combinations_with_replacement(range(5), 3):
        if r + s + t == 4:
            equations.append(sp.expand(w[r] * w[s] + w[s] * w[t] + w[t] * w[r] + 1))
    # A direct generating-function oracle. Pair (u+zv)^4 against (u+tw)^4.
    z, t, x, y, h = sp.symbols("z t x y h")
    bracket = sp.Poly((z * t * x - t * y - z * h) ** 4, z, t)
    one = sum(
        coeff * (-1) ** (i + j) * w[4 - i] * w[4 - j]
        for (i, j), coeff in bracket.terms()
    )
    cyclic = sum(
        one.xreplace(dict(zip((x, y, h), perm)))
        for perm in ((x, y, h), (y, h, x), (h, x, y))
    )
    assert sp.expand(cyclic.subs({a: 1, b: -5, c: 10}) + (x + y + h) ** 4) == 0
    for r, s, t in combinations_with_replacement(range(5), 3):
        if r + s + t == 4:
            mult = comb(4, r) * comb(4 - r, s)
            v = sp.Poly(cyclic, x, y, h).coeff_monomial(x**r * y**s * h**t)
            assert sp.expand(v / mult + 1) == equations.pop(0)
    basis = sp.groebner(sp.Poly(cyclic + (x + y + h) ** 4, x, y, h).coeffs(), a, b, c)
    assert [p.monic().as_expr() for p in basis.polys] == [
        a - c / 10,
        b + c / 2,
        c**2 - 100,
    ]
    print("two traces, N >= 3", list(basis))


def mul(left, right):
    return [
        sum(left[i] * right[k - i] for i in range(len(left)) if 0 <= k - i < len(right))
        for k in range(len(left) + len(right) - 1)
    ]


def power(v, k):
    result = [1]
    for _ in range(k):
        result = mul(result, v)
    return result


def level(order, values, orientation, incoming=0):
    """The actual degree-five polynomial without its common coefficient."""

    def kernel(i, j):
        x, y = values[i], values[j]
        return (
            x**5
            - 5 * y * x**4
            + 10 * y * y * x**3
            + orientation[order[i], order[j]] * (x - y) ** 5 / 2
        )

    return sum(
        kernel(i, j) for i in range(len(values)) for j in range(len(values))
    ) + 2 * incoming * sum(x**5 for x in values)


def square(order, x, y, orientation, incoming=0):
    """Differentiate the whole quintic by interpolation in a matrix unit.

    The binary degree-four coefficients of the gradient are obtained from
    its five values, independent of the root or triangle reductions.
    """

    def value(index, t):
        values = [Fraction(u + t * v) for u, v in zip(x, y)]

        def shift(j):
            displaced = values.copy()
            displaced[index] += j
            return level(order, displaced, orientation, incoming)

        return (
            sum(c * shift(d) for d, c in enumerate((-137, 300, -300, 200, -75, 12)))
            / 300
        )

    result = 0
    for i in range(len(order)):
        vals = [value(i, t) for t in range(5)]
        mono = [Fraction(0) for _ in range(5)]
        for k, v in enumerate(vals):
            basis = [1]
            for j in range(5):
                if j != k:
                    basis = mul(basis, [Fraction(-j, k - j), Fraction(1, k - j)])
            mono = [m + v * c for m, c in zip(mono, basis)]
        result += sum((-1) ** r * mono[r] * mono[4 - r] / comb(4, r) for r in range(5))
    return result / 2


def bare(order, x, y):
    return sum(
        plane_anomaly(
            [v for v, i in zip(x, order) if i == j],
            [v for v, i in zip(y, order) if i == j],
        )
        for j in set(order)
    )


def blocks():
    rng = Random(1776)
    passed = 0
    for sizes in (
        (1,),
        (2,),
        (3,),
        (1, 1),
        (1, 2),
        (3, 1),
        (1, 1, 1),
        (1, 3, 2),
        (2, 1, 1, 1),
    ):
        order = [j for j, n in enumerate(sizes) for _ in range(n)]
        n = len(order)
        s = {(i, j): (i > j) - (i < j) for i in set(order) for j in set(order)}
        x = [rng.randrange(-4, 5) for _ in order]
        y = [rng.randrange(-4, 5) for _ in order]
        assert square(order, x, y, s) == -bare(order, x, y)
        if n > 1:
            area = sum(
                (x[i] * y[j] - x[j] * y[i]) ** 4 for i, j in combinations(range(n), 2)
            )
            assert square(order, x, y, s, 1) + bare(order, x, y) == -4 * area
        passed += 1
    print("polarized block checks including incoming flux", passed)
    for n in range(3, 6):
        totals = [0, 0]
        pairs = list(combinations(range(n), 2))
        for signs in product((-1, 1), repeat=len(pairs)):
            s = dict(zip(pairs, signs))
            s.update({(j, i): -v for (i, j), v in list(s.items())})
            factors = {
                s[i, j] * s[i, k] + s[j, i] * s[j, k] + s[k, i] * s[k, j]
                for i, j, k in combinations(range(n), 3)
            }
            assert factors <= {1, -3}
            totals[-3 in factors] += 1
        assert totals[0] == factorial(n)
        print("orientations", n, "pass", totals[0], "fail", totals[1])
    cyclic = {
        (i, j): (0 if i == j else 1 if (i - j) % 3 == 1 else -1)
        for i, j in product(range(3), repeat=2)
    }
    assert square([0, 1, 2], [1, 0, 0], [0, 1, 0], cyclic) == -4
    print("direct three-cycle residual -4")


def phase():
    x, y = sp.symbols("x y")
    coefficients = [(-1) ** i * comb(5, i) for i in range(3)]
    assert coefficients == [1, -5, 10]
    assert Fraction(1, 2**5 * factorial(5)) == Fraction(1, 3840)
    cross = sum(a * x**i * y ** (5 - i) for i, a in enumerate(coefficients))
    assert sp.expand(cross - cross.xreplace({x: y, y: x}) - (y - x) ** 5) == 0
    char = sp.symbols("N c1 c2 c3 c4 c5")
    p1, p2 = sp.symbols("p1 p2")
    root = [1, 0, -p1 / 48, 0, (9 * p1**2 - 8 * p2) / 23040]
    assert sp.expand(power(root, 2)[4] - (7 * p1**2 - 4 * p2) / 5760) == 0
    fields = mul(root, char)
    tau = sp.expand(sum((-1) ** i * fields[i] * fields[5 - i] for i in range(3)))
    N, c1, c2, c3, c4, c5 = char
    assert (
        sp.expand(
            tau
            - (N * c5 - c1 * c4 + c2 * c3 - N * p1 * c3 / 24 + N * p1**2 * c1 / 2304)
        )
        == 0
    )
    print("unshifted RR phase density", tau)
    # Character numbers on (S^2)^5. The coefficient of the five factors
    # integrates to one. Products are in Q[e_i]/(e_i^2).
    for n in range(2, 9):
        lines = [(1, 1, 0, 0, 0), (0, 0, 1, 1, 1)] + [(0,) * 5] * (n - 2)

        def characteristic(subset):
            return sum(sp.prod(v[i] for i in subset) for v in lines)

        integral = sum(
            (-1) ** k
            * characteristic(subset)
            * characteristic(set(range(5)) - set(subset))
            for k in range(3)
            for subset in combinations(range(5), k)
        )
        parity = sum(
            sp.prod(a - b for a, b in zip(u, v)) for u, v in combinations(lines, 2)
        )
        assert integral == 1 and (integral - parity) % 2 == 0
    print("split gauge bundle, ranks 2 through 8, integral 1, phase -1")


if __name__ == "__main__":
    double_trace()
    blocks()
    phase()
