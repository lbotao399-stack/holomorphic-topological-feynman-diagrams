"""Phase-mixing tests on the reduced cubic and the large-area limit."""

from fractions import Fraction as Q
from math import ceil, floor, factorial
from pathlib import Path
import sys

import sympy as sp

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from edge_moments import atan

assert __debug__


def finite():
    x, v, w = sp.symbols("x sigma2 sigma3_squared")
    b3 = -Q(323, 675675)
    # The first four coefficients of F, with s*d = sigma2/24 and
    # s**3*V = -sigma3_squared/1536.
    c = [v**k / (4**k * factorial(2 * k + 1)) for k in range(4)]
    c[3] -= b3 * w / 1536
    assert sp.expand(c[3]) == v**3 / 322560 + 323 * w / 1037836800
    more = sp.symbols("c4:8")
    D = sum(
        (-1) ** k * (2 * k + 1) * a * x ** (2 * k) for k, a in enumerate(c + list(more))
    )

    def d(j):
        return D.subs(x, j * x)

    def lead(h, order, coeff):
        f = sp.Poly(h, x)
        assert all(f.nth(i) == 0 for i in range(order))
        val = sp.factor(f.nth(order))
        assert sp.expand(val - coeff) == 0
        print("first order", order, "coefficient", val)

    lead(1 + d(2) - 2 * d(1) ** 2, 6, -323 * w / 2471040)
    lead((1 - d(2)) * (1 - d(4)) - (d(1) - d(3)) ** 2, 8, 323 * v * w / 205920)
    moments = [sp.factor(c[k] * factorial(2 * k + 1)) for k in range(4)]
    assert moments[2] == moments[1] ** 2
    assert sp.expand(moments[3] - moments[1] ** 3) == 323 * w / 205920
    print("even moments of theta/2", *moments)
    # Positive-definite functions on the line satisfy the three-point test.
    a, b = sp.symbols("a b")
    assert (
        sp.Matrix([[1, a, b], [a, 1, a], [b, a, 1]]).det().expand()
        == ((1 - b) * (1 + b - 2 * a * a)).expand()
    )


def profile():
    l2, l3, t, y = sp.symbols("L2 L3 t y")
    m, n, o = sp.symbols("m n o")
    B = 1 + sp.Rational(1, 10) * t**2 / 16 + l2 * t**4 / 256 + l3 * t**6 / 4096
    r = [sp.expand(B).coeff(t, 2 * j) * 4**j * factorial(2 * j) for j in range(4)]
    assert r == [1, sp.Rational(1, 20), 3 * l2 / 2, 45 * l3 / 4]
    diff = sp.factor(r[1] * r[3] - r[2] ** 2)
    assert sp.expand(diff - sp.Rational(9, 16) * (l3 - 4 * l2**2)) == 0
    print("interpolation moments", *r)
    print("sixth determinant", diff)
    # The monic quadratic orthogonal to 1,y, with y the squared slope.
    G = sp.Matrix([[1, m], [m, n]])
    J = sp.Matrix([[m, n], [n, o]])
    poly = y**2 - (o - m * n) / (n - m * m) * y + (m * o - n * n) / (n - m * m)
    assert not sp.cancel((y * G - J).det() - G.det() * poly)
    assert sp.cancel(poly.subs(y, m)) == m * m - n
    for i in (0, 1):
        assert (
            sp.cancel(
                sum(poly.coeff(y, j) * [1, m, n, o][i + j] for j in (1, 2))
                + poly.subs(y, 0) * [1, m][i]
            )
            == 0
        )
    lines = (here / "edge_moments.log").read_text().splitlines()

    def row(name):
        (line,) = [
            s
            for s in lines
            if s.startswith(name + " ") and not s.startswith(name + " +")
        ]
        return tuple(map(Q, line[len(name) :].split()))

    def bound(name):
        (line,) = [
            l
            for l in (here / "edge_six.log").read_text().splitlines()
            if l.startswith(name + " times ")
        ]
        return tuple(Q(int(v), 10**20) for v in line.split()[-2:])

    pi2 = (
        (16 * atan(5, 24) - 4 * atan(239, 9)) ** 2,
        (16 * atan(5, 25) - 4 * atan(239, 10)) ** 2,
    )
    a, b, c, d = row("E2")
    assert a == Q(1, 10)
    A, B, C, D = row("E4")
    values = [(a * b - 4 * (A + B * p)) / 2 for p in reversed(pi2)]
    assert values == [
        row("L1 and L2")[1] + p * row("L1 and L2")[2] for p in reversed(pi2)
    ]
    L, H = values
    l, h = bound("L3")
    k, K = bound("lower insertions")
    lower, upper = bound("E6")
    for p, z in zip(pi2, reversed(values)):
        assert k < (c * z + d * a * a - 4 * a * (C + D * p)) / 3 < K

    def interval(label, x0, x1, digits=12):
        assert x0 <= x1
        print(label, "times", 10**digits, floor(x0 * 10**digits), ceil(x1 * 10**digits))

    assert a * b / 2 < Q(1, 300) < L
    interval("mu4 - 2 mu2^2", 3 * L / 2 - Q(1, 200), 3 * H / 2 - Q(1, 200))
    print("without bare four", 3 * a * b / 4 - Q(1, 200))
    threshold_low, threshold_high = 3 * (4 * L * L - K) / 16, 3 * (4 * H * H - k) / 16
    assert 0 < threshold_low < threshold_high < lower
    interval("E6 needed", threshold_low, threshold_high, 20)
    assert K < 4 * L * L and l > 4 * H * H
    for name, i, j in (("with bare six", l, h), ("without bare six", k, K)):
        interval(name, 9 * (i - 4 * H * H) / 16, 9 * (j - 4 * L * L) / 16)
    # Bound both nodes by sign at four rational arguments. Evaluate the
    # determinant without division so every term is monotone in each input.
    M = Q(1, 20)
    N0, N1 = 3 * L / 2, 3 * H / 2
    O0, O1 = 45 * l / 4, 45 * h / 4
    for x, j in [
        (Q(6, 1000), 1),
        (Q(36, 1000), -1),
        (Q(108, 1000), -1),
        (Q(229, 1000), 1),
        (Q(1, 4), 1),
    ]:
        lo = (N0 - M * M) * x**2 - (O1 - M * N0) * x + M * O0 - N1 * N1
        hi = (N1 - M * M) * x**2 - (O0 - M * N1) * x + M * O1 - N0 * N0
        if x > M:
            # Combine the two appearances of the unknown sixth moment.
            lo += (O1 - O0) * M
            hi -= (O1 - O0) * M
        else:
            lo += (O1 - O0) * x
            hi -= (O1 - O0) * x
        assert lo > 0 if j == 1 else hi < 0
        interval("node test " + str(x), lo, hi)
    # Any representation needs support at least sqrt(y_plus).
    assert Q(328, 1000) ** 2 < Q(108, 1000) and Q(479, 1000) ** 2 > Q(229, 1000)
    assert Q(229, 1000) < Q(1, 4)


if __name__ == "__main__":
    finite()
    profile()
