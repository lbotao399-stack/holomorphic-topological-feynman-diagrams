"""Unit-area phases in the two-loop heat and ordered M2 endpoint integrals."""

import sys
from fractions import Fraction as Q
from itertools import permutations, product
from math import prod
from pathlib import Path

import sympy as sp

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import endpoint as line
import reduced as heat


def bulk():
    a = b = Q()
    for shape, sign in zip(heat.SHAPES, (1, -1), strict=True):
        phases = list(heat.signed_powers(shape))
        assert len(phases) == 64
        for j in range(4):
            picks = []
            for index, (z, first, deriv) in enumerate(phases[16 * j : 16 * (j + 1)]):
                if z.is_constant() and z:
                    assert z in (-1, 1)
                    p = Q(str(heat.integral(shape, first * z)))
                    q = Q(str(heat.integral(shape, deriv)))
                    picks.append((index, int(str(z)), p, q))
                    a += sign * p
                    b += sign * q
            assert len(picks) == int(sign == 1 or j < 2)
            for i, z, p, q in picks:
                if sign == 1:
                    assert (p, q) == (-Q(1, 280), Q(1, 40))
                else:
                    assert (p, q) == (-Q(1, 140), 0)
                print("heat", shape, j, "phase", i, z, "moments", p, q)
    assert a == 0 and b == Q(1, 10)
    print("heat constant and limit", a, b)
    return b


def unit_phases(areas, shape):
    # The phases are affine in the conductance simplex and separately
    # in each tail. In shape 132 the two ordered tails occur jointly linearly.
    a, b, c, u, v, r = line.a, line.b, line.c, line.u, line.v, line.r
    for choices in product((-1, 1), repeat=4):
        signs = (1, *choices)
        value = sp.expand(
            sum(x * y for x, y in zip(signs, areas, strict=True)).subs(c, 1 - a - b)
        )
        for powers, _ in sp.Poly(value, a, b, u, v, r).terms():
            assert max(powers) <= 1 and sum(powers[:2]) <= 1
            if shape == (1, 3, 2):
                assert sum(powers[2:4]) <= 1
        for x, y in ((0, 0), (1, 0), (0, 1)):
            for i, j, k in product((0, 1), repeat=3):
                if shape == (1, 3, 2) and i < j:
                    continue
                assert abs(value.xreplace({a: x, b: y, u: i, v: j, r: k})) <= 1
        if value.is_number and abs(value) == 1:
            yield prod(signs) * int(value)


def wilson():
    vals = []
    for shape in ((1, 3, 2), (2, 2, 2), (2, 2, 1)):
        triple = sum(shape) == 5
        result = Q()
        for perm in permutations(range(3 if triple else 2)):
            if shape == (2, 2, 2) and perm == (1, 0):
                continue
            words, probes, flow, _ = line.graph(triple, shape, perm)
            areas, ordered = line.vertex(words, probes, flow)
            if triple:
                m = perm.index(1)
                tests = [
                    areas + [line.det(y, z), line.det(x, line.add(y, z))]
                    for x, y, z in (ordered, ordered[::-1])
                ]
                factor = -line.u * line.v
                divisor = 6
            else:
                m = -1
                tests = [areas + [line.det(*ordered[::-1])]]
                factor = (line.u - line.v) * (
                    1 if shape == (1, 3, 2) and perm == (0, 1) else -1
                )
                divisor = 2
            weights = [list(unit_phases(t, shape)) for t in tests]
            term = (
                sum(map(sum, weights))
                * line.integ(line.convert(factor), shape, m)
                / divisor
            )
            print("ordered", shape, perm, weights, "moment", term)
            result += term
        vals.append(16 * result)
    assert vals == [Q(1, 15), 0, Q(1, 45)]
    print("square 132, square 222, tree 221", *vals)
    return vals[0] + vals[1], vals[2]


def main():
    b = bulk()
    pair, tree = wilson()
    linear = b - pair + tree
    assert linear == Q(1, 18)
    assert (pair - tree) / b == Q(4, 9)
    print("linear and Wilson fractions", linear / b, (pair - tree) / b)
    x = sp.Symbol("x", positive=True)

    def derivative(f):
        return (x * f.diff(x) - f) / 2

    first = derivative(sp.sinh(x))
    second = derivative(first)
    assert sp.simplify(4 * second - ((x * x + 1) * sp.sinh(x) - x * sp.cosh(x))) == 0
    assert sp.limit(first / (4 * x**2 * sp.sinh(x)), x, 0) == sp.Rational(1, 24)
    for label, y in (("bulk", b), ("line", linear), ("Wilson", pair - tree)):
        print("fixed e nonzero large area", label, y / 16)
    print("e zero first", Q(1, 24))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
