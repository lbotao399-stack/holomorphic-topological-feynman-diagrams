"""LLC heat cuts and ordered Wick contractions, with background matter tests."""

from fractions import Fraction
from itertools import permutations, product

import sympy as sp


def heat():
    # Lower dotted components are independent variables before the Gaussian.
    u, v, w, x = sp.symbols("u v w x")
    blocks = [
        sp.Matrix([[1, 0, -1, 0], [0, 1, 0, -1]]),
        sp.eye(4)[:2, :],
        sp.eye(4)[2:, :],
    ]
    dots = [sp.Matrix([[u - w, v - x]]), sp.Matrix([[u, v]]), sp.Matrix([[w, x]])]
    for cut in range(3):
        forms = [
            block if edge == cut else dots[edge] * block
            for edge, block in enumerate(blocks)
        ]
        wedge = sp.Matrix.vstack(*forms).det().expand()
        assert (-1) ** cut * wedge == u * x - v * w
        print("heat edge", ("12", "13", "23")[cut], "raw wedge", wedge)
    # Holomorphic plane waves shift the lower antiholomorphic means by 2 M^-1.
    p, q, r, s = sp.symbols("p q r s")
    a, b, c = sp.symbols("a b c", positive=True)
    M = sp.Matrix([[1 / a + 1 / b, -1 / a], [-1 / a, 1 / a + 1 / c]])
    means = 2 * M.inv() * sp.Matrix([[p, q], [r, s]])
    pi = sp.pi
    for t in (a, b, c):
        integrand = (
            (-8) ** 2
            * (-1 / (32 * pi**2)) ** 3
            * t
            / (a * b * c) ** 3
            * (2 * pi) ** 4
            / M.det() ** 2
            * means.det()
        )
        assert (
            sp.cancel(integrand + (p * s - q * r) * t / ((a + b + c) ** 3 * 8 * pi**2))
            == 0
        )
    # Non-cut times are divided by epsilon. Do both antiderivatives before
    # taking the upper cutoff to infinity.
    R = sp.Symbol("R", positive=True)
    integral = sp.integrate((1 + a + b) ** (-3), (a, 1, R), (b, 1, R))
    assert sp.limit(integral, R, sp.oo) == sp.Rational(1, 6)
    assert (
        sp.simplify(integral - (sp.Rational(1, 6) - 1 / (2 + R) + 1 / (2 + 4 * R))) == 0
    )
    print("Each face", sp.factor(integral), "at L/epsilon = R, limit 1/6")
    return Fraction(-1, 8) * 3 * Fraction(1, 6)


def remove(word, letter):
    pos = word.index(letter)
    odd = letter[0] in ("beta", "c")
    sign = (-1) ** sum(x[0] in ("beta", "c") for x in word[:pos]) if odd else 1
    del word[pos]
    return sign


def wick():
    edges = [(1, 2), (1, 3), (2, 3)]
    # Each beta contracts with a different gamma. Check both orientations
    # and *every* edge ordering, including the form reordering sign.
    signs = []
    for order in permutations(edges):
        inv = sum(order[i] > order[j] for i in range(3) for j in range(i + 1, 3))
        for direction in product((0, 1), repeat=3):
            pairs = [
                edge[:: 1 - 2 * flip]
                for edge, flip in zip(order, direction, strict=True)
            ]
            letters = [
                (field, i) for i in (1, 2, 3) for field in ("c", "gamma", "beta")
            ]
            sign = (-1) ** inv
            for i, j in reversed(pairs):
                if ("beta", i) not in letters or ("gamma", j) not in letters:
                    break
                sign *= -remove(letters, ("gamma", j)) * remove(letters, ("beta", i))
            else:
                assert letters == [("c", 1), ("c", 2), ("c", 3)]
                assert sign == -1
                signs.append(sign)
    assert len(signs) == 12
    print(
        "Matter cycles, ordered tests", len(signs), "relative signs", sorted(set(signs))
    )
    # Other directed graphs would require a different species at each end.
    cycles = []
    for species in product(("gauge", "matter", "W"), repeat=3):
        for direction in product((0, 1), repeat=3):
            pairs = [
                edge[:: 1 - 2 * flip]
                for edge, flip in zip(edges, direction, strict=True)
            ]
            if {i for i, _ in pairs} != {1, 2, 3} or "W" in species:
                continue
            if any(
                species[i - 1] == "matter" and species[j - 1] != "matter"
                for i, j in pairs
            ):
                continue
            cycles.append(species)
    assert sorted(cycles) == [("gauge",) * 3] * 2 + [("matter",) * 3] * 2
    return signs[0]


def colour():
    # Full noncommuting trace on matrix units, including distinct adjoint
    # slots. For End(V) use the commutator action, the scalar slot is zero.
    tests = 0
    for n in (2, 3):
        units = []
        for i, j in product(range(n), repeat=2):
            unit = sp.zeros(n)
            unit[i, j] = 1
            units.append(unit)
        ad = [
            sp.kronecker_product(t, sp.eye(n)) - sp.kronecker_product(sp.eye(n), t.T)
            for t in units
        ]
        for i, j, k in product(range(n * n), repeat=3):
            a, b, c = (units[l] for l in (i, j, k))
            A, B, C = (ad[l] for l in (i, j, k))
            assert (A * (B * C + C * B)).trace() == 0
            matter = (a * b * c + c * b * a).trace()
            assert matter == (a * (b * c + c * b)).trace()
            assert matter + ((-a.T) * ((-b.T) * (-c.T) + (-c.T) * (-b.T))).trace() == 0
            tests += 1
    print("Ordered matrix-unit triples", tests, "adjoint zero, conjugate pair zero")
    assert sum(q**3 for q in [1, 1, 1, -3]) == -24


def main():
    # Strip pi^-2 and i*g^3 = (-i*g)^3.
    coefficient = heat() * wick() * Fraction(1, 2) ** 2 * Fraction(1, 2)
    assert coefficient == Fraction(1, 128)
    print("coefficient of Tr_R(t_A {t_B,t_C}) in units i g^3/pi^2", coefficient)
    colour()
    print("U(1) charges (1,1,1,-3), same units", coefficient * 2 * (-24))


if __name__ == "__main__":
    main()
