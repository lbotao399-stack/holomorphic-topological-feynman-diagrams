"""Planar geometric six-loop sign, lower-loop node and six-frame subtraction."""

import json
import sys
from itertools import product
from math import ceil, floor, prod
from pathlib import Path

from sympy import Matrix, Poly, Rational as Q, expand, resultant, symbols

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ray_four as four
import ray_theta as theta
from edge_moments import atan, disk
from four_wave_probe import gaps, row

here = Path(__file__).resolve().parent
pi2, L3 = symbols("pi2 L3")
L1, c, d = map(Q, row("edge_moments.log", "L1 and L2 "))
L2 = c + d * pi2
assert L1 == Q(1, 10) and d < 0
PI = [
    Q((16 * atan(5, 32) - 4 * atan(239, 13)) ** 2),
    Q((16 * atan(5, 33) - 4 * atan(239, 12)) ** 2),
]
EDGE = [Q(n) / 10**20 for n in row("edge_six.log", "L3 times 10^20 ")]
assert 9 < PI[0] < PI[1] < 10 and 0 < EDGE[0] < EDGE[1]
frames = (*gaps, (1, 1, 1), (1, 2, 1))


def bounds(expr):
    """Affine in L3, polynomial in pi^2. Use both L3 endpoints and Horner."""
    assert Poly(expr, L3).degree() <= 1
    vals = []
    for l3 in EDGE:
        lo = hi = 0
        for a in Poly(expr.subs(L3, l3), pi2).all_coeffs():
            corners = [a + x * y for x, y in product(PI, (lo, hi))]
            lo, hi = min(corners), max(corners)
        vals.extend((lo, hi))
    return min(vals), max(vals)


def ratio(num, den):
    bottom = bounds(den)
    assert prod(bottom) > 0
    values = [x / y for x, y in product(bounds(num), bottom)]
    return min(values), max(values)


def enclose(interval, scale):
    return floor(interval[0] * scale), ceil(interval[1] * scale)


def basis(L, p, q):
    return (L**4, L**2 * (p + q), p**2 + q**2, p * q)


def shape(X, Y, Z):
    L, p, q = X + 2 * Y + Z, Y * (X + Y + Z), (X + Y) * (Y + Z)
    assert q - p == X * Z
    return (1, L**2, p + q, *basis(L, p, q))


def theta_moments():
    """Integrate the undivided sextics on a triangular degree-six mesh."""
    sh = theta.shape133
    assignments = list(theta.saturated(sh))
    assert not list(theta.saturated((2, 2, 3))) and len(assignments) == 8
    matrix, raw = [], []
    for X in range(1, 8):
        for Y in range(1, 9 - X):
            accum = [theta.theta["RING"].constant(0) for _ in range(2)]
            for order, eps in assignments:
                det, areas = theta.geometry(sh, order, X, Y)
                sign = det * theta.theta["sign"](order) * prod(eps)
                fourth = sum(area**4 for area in areas)
                accum[0] += sign * fourth
                accum[1] += sign * (sum(area**2 for area in areas) ** 2 - fourth)
            raw.append([theta.integral(sh, accum[0]), theta.integral(sh, accum[1]) / 2])
            matrix.append([X * b for b in shape(X, Y, 1)[3:]])
    M, B = Matrix(matrix), Matrix(raw)
    assert M.shape == (28, 4)
    result = (M.T * M).inv() * M.T * B
    assert M * result == B
    print("undivided theta sextics", M.rows, "points")
    for vals in result.tolist():
        print("S4 S22", *vals)
    return result


def square_moment():
    lines = iter((here / "ray_four.log").read_text().splitlines())
    matrix, raw = [], []
    for i, probe in enumerate(four.probes):
        x, y, z = four.minors(probe)
        L, p, q = x + y - z, x * (y - z), y * (x - z)
        matrix.append([(q - p) * v for v in basis(L, p, q)])
        total = Matrix.zeros(4, 1)
        for graph in four.graphs:
            line = next(lines).split()
            assert line[:6] == ["probe", *map(str, (x, y, z)), "graph", str(graph)]
            values = tuple(map(Q, line[6:]))
            if i < 2:
                assert values == four.historical(i, graph)
            total += Matrix(values)
        raw.append(total[:2])
        square, pair = total[0] + pi2 * total[1], total[2] + pi2 * total[3]
        unmarked = (
            -(q - p)
            * (
                (4 * L2 - Q(19, 2268)) * L**2
                + (Q(169, 12600) - 2 * L2 - L1**2) * (p + q)
            )
            / 16
        )
        assert expand(square + 2 * pair - L**2 * unmarked) == 0
        print("probe", x, y, z, "square", *total[:2], "pair", *total[2:])
    assert next(lines, None) is None
    M = Matrix(matrix)
    print("undivided square minor", M.det())
    assert M.det() == 864
    C = M.inv() * Matrix(raw)
    for vals in C.tolist():
        print("S2", *vals)
    return C


def coefficients():
    B, C = theta_moments(), square_moment()
    tree = -L3 * Matrix([6, -9, 2, 2]) + L1 * L2 * Matrix([0, 1, -2, -2])
    two = 4 * B * Matrix([L2, L1**2])
    four_loop = -16 * L1 * C * Matrix([1, pi2])
    six = -tree - two - four_loop
    low = json.loads((disk / "low.json").read_text())
    assert list(B[0, :]) == [-Q(low["two_" + k]) for k in ("four", "pair")]
    assert list(C[0, :]) == [-Q(t) for t in low["four_square"]]
    shifted = sum(Q(a) * pi2**i for i, a in enumerate(low["A6_minus_T6_over_six"]))
    assert expand(six[0] - 6 * L3 - 384 * shifted) == 0
    print("first coordinates agree with triangle moments")
    for value in six:
        print("bare six", value)
    return Matrix.hstack(tree, two, four_loop, six)


def threshold(a, b, c, d, upper):
    # The sharp lower endpoint is linear in the same unknown soft moment
    # that fixes the cubic. All other angular coefficients are positive
    # even at the threshold at which that endpoint vanishes.
    assert a.diff(L3) == Q(15, 8)
    critical = -a.subs(L3, 0) / a.diff(L3)
    assert critical == (
        Q(320399866104671, 37661021798400000) * pi2
        - Q(540117714436141, 6436209780000000)
    )
    for term in (b, c, d):
        assert bounds(term.subs(L3, critical))[0] > 0 and term.diff(L3) > 0
    assert expand(a + 2 * b + 2 * c + d - upper) == 0
    assert expand(Q(5, 16) * upper - a) == (
        Q(67625624485721, 3347646382080000) * pi2 - Q(159981782411539, 802436544000000)
    )
    e2 = list(map(Q, row("edge_moments.log", "E2 1/10 ")))
    e4 = list(map(Q, row("edge_moments.log", "E4 ")))
    K = (L2 * e2[1] + L1**2 * e2[2] - 4 * L1 * (e4[2] + pi2 * e4[3])) / 3
    ecrit = 3 * (critical - K) / 16
    elo = Q(row("edge_six.log", "E6 times 10^20 ")[0]) / 10**20
    assert 0 < bounds(ecrit)[0] < bounds(ecrit)[1] < elo
    assert expand(a - 10 * (3 * (L3 - K) / 16 - ecrit)) == 0
    for label, term in (
        ("L3 threshold", critical),
        ("soft threshold", ecrit),
        ("infimum", a),
        ("supremum", upper),
        ("5/16 supremum minus infimum", Q(5, 16) * upper - a),
    ):
        print(label, "times 10^20", *enclose(bounds(term), 10**20))
    # At X=Y=Z=1 the angular variables are r=4, rho=0.
    equal = 16 * (16 * a + 4 * b + c)
    assert bounds(equal)[0] > 0 and bounds(equal.subs(L3, K))[1] < 0
    print("equal gaps times 10^12", *enclose(bounds(equal), 10**12))
    print(
        "equal gaps with E6 omitted times 10^12",
        *enclose(bounds(equal.subs(L3, K)), 10**12),
    )


def angular(coeff):
    r, rho = symbols("r rho")
    p, q = (r - 1) / 4, (r - rho) / 4
    monomials = Matrix([[r**2, r * (p + q), p**2 + q**2, p * q]])
    for label, expr, signs in zip(
        ("tree", "two", "four", "six"),
        monomials * coeff,
        ("----", "-+++", "++++", "++++"),
        strict=True,
    ):
        polynomial = Poly(expr, r, rho)
        a, b, c, d = [polynomial.coeff_monomial(m) for m in (r**2, r, 1, rho)]
        assert (
            expand(expr - a * r**2 - b * r * (1 + rho) - c * (1 + rho**2) - d * rho)
            == 0
        )
        intervals = [bounds(k) for k in (a, b, c, d)]
        assert all(
            lo > 0 if s == "+" else hi < 0
            for (lo, hi), s in zip(intervals, signs, strict=True)
        )
        print(label, "angular times 10^9", *(enclose(t, 10**9) for t in intervals))
        if label == "six":
            threshold(a, b, c, d, coeff[0, 3])
        if label == "two":
            assert bounds(a + b + c)[0] > 0
            for endpoint, lower in ((0, 94018), (1, 184349)):
                z = expr.subs(rho, endpoint)
                assert bounds(z.subs(r, Q(lower, 10000)))[0] > 0
                assert bounds(z.subs(r, Q(lower + 1, 10000)))[1] < 0
                print("two-loop node rho", endpoint, "times 10^4", lower, lower + 1)
            res = Poly(resultant(expr.subs(pi2, 0), expr.diff(pi2), r), rho)
            assert res.degree() == 4 and min(res.all_coeffs()) > 0
            print("primitive resultant", *res.primitive()[1].all_coeffs())


def filters(coeff):
    M = Matrix([shape(*g) for g in frames])
    values = M[:, 3:] * coeff
    weights = Matrix([[1, 1, -1, -1]])
    assert weights * M[:4, :] == Matrix([[0, 0, 0, 0, 60, 48, 12]])
    signed = weights * values[:4, :]
    assert bounds(signed[0])[0] > 0
    assert bounds(signed[1] + signed[2])[0] > 0
    assert bounds(signed[3])[1] < 0
    for label, expr in zip(("tree", "two", "four", "six"), signed, strict=True):
        print("four frames", label, expr, "times 10^12", *enclose(bounds(expr), 10**12))
    # First three responses are an invertible row transformation of 1,L^2,p+q.
    minor = 4 * L2 * Q(169, 12600) - (2 * L2 + L1**2) * Q(19, 2268)
    assert bounds(minor)[0] > 0 and M[:3, :3].det() == -60
    D = M[:, :3].row_join(values[:, 1:3])
    cofactor = Matrix(
        [
            (-1) ** j * D[[i for i in range(6) if i != j], :].det(method="domain-ge")
            for j in range(6)
        ]
    )
    assert all(expand(k) == 0 for k in cofactor.T * D)
    base = -cofactor[5]
    for j, sign in enumerate("--+++-"):
        lo, hi = ratio(cofactor[j], base) if j < 5 else (-1, -1)
        assert lo > 0 if sign == "+" else hi < 0
        print("six frames weight", j + 1, "times 10^5", *enclose((lo, hi), 10**5))
    bare = expand(cofactor.dot(values[:, 3]))
    assert expand(bare + cofactor.dot(values[:, 0])) == 0
    interval = ratio(bare, base)
    assert Q(45, 10000) < interval[0] < interval[1] < Q(89, 1000)
    print("six frames bare times 10^12", *enclose(interval, 10**12))
    rational = Matrix.hstack(
        *(v for m in (coeff[:, 1], coeff[:, 2]) for v in (m.subs(pi2, 0), m.diff(pi2)))
    )
    assert rational.det() != 0
    print("lower-loop rational determinant", rational.det())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    matrix = coefficients()
    angular(matrix)
    filters(matrix)
