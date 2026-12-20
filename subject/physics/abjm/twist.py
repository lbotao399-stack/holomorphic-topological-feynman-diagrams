"""Shifted gauge fluxes and a regular all-genus Bethe trace, U(1)_5 x U(2)_{-4}."""

from itertools import combinations

from sympy import (
    I,
    Poly,
    Rational,
    cancel,
    expand,
    eye,
    kronecker_product,
    symbols,
    zeros,
)


def exponents():
    m, n1, n2, eta, k, h, N1, N2 = symbols("m n1 n2 eta k h N1 N2")
    left, right = n1 + eta, n2 + eta + m / 2
    assert expand(left - right - m / 2) == n1 - n2 - m
    assert expand(right - left - m / 2) == n2 - n1
    assert expand((k + h) * left - (k + h) * n1) == expand((k + h) * eta)
    assert expand(-k * right + k * n2) == expand(-k * (eta + m / 2))
    assert expand(N1 * (left - n1)) == N1 * eta
    assert expand(N2 * (right - n2)) == expand(N2 * (eta + m / 2))
    # Exponents for one extra unit of genus with node shifts e1,e2.
    # D1,D2 denote the products of the classical flux factors in each node.
    # A,B denote the two chiral doublet determinants BEFORE their exponents.
    for e1, e2 in [(0, Rational(1, 2)), (-Rational(1, 2), 0)]:
        assert e2 - e1 == Rational(1, 2)
        ratio = [2 * e1, 2 * e2, -2 + 1, 0 + 1]
        lhs = [1, 0, 1, -1]
        rhs = [0, 1, -1, 1]
        assert ratio == [2 * e1 * a + 2 * e2 * b for a, b in zip(lhs, rhs)]
    print("Integral arrow powers and both half-flux square identities passed")


def regular_pairs():
    # Direct sum over y1,y2. Trace over x^5=1 is five times the
    # coefficient of x^0 after Laurent reduction modulo x^5-1.
    x = symbols("x")
    values = []
    for a, b in combinations([I, -I, I**2, I**4], 2):
        denominator = (1 - a / b) * (1 - b / a)
        assert denominator != 0 and a**4 == b**4 == 1
        # Two reciprocal pairs make the matter flux ratio identically one.
        for u in [a, b]:
            first = (1 - 2 * x / u) * (1 - 3 * x / u)
            second = (1 - u / (2 * x)) * (1 - u / (3 * x))
            assert cancel(6 * x * x / u**2 * second / first) == 1
            assert (
                Poly(first, x, extension=I).gcd(Poly(x**5 - 1, x, extension=I)).degree()
                == 0
            )
        P = Poly(
            cancel(
                80
                * a
                * b
                * (1 - 2 * x / a)
                * (1 - 3 * x / a)
                * (1 - 2 * x / b)
                * (1 - 3 * x / b)
                / (6 * denominator)
            ),
            x,
            extension=I,
        )
        s = (a * b) ** (-2)
        assert s in [1, -1]
        values.append((s, P))
    counts = [5 * sum(sign == v for sign, _ in values) for v in [1, -1]]
    assert counts == [10, 20]
    print("Regular solutions modulo the Weyl group by insertion sign:", counts)
    for m in range(7):
        parts = {1: 0, -1: 0}
        for sign, P in values:
            trace = 5 * sum(c for (j,), c in (P**m).terms() if (j - 2 * m) % 5 == 0)
            parts[sign] += trace
        yield (expand(parts[1]), expand(parts[-1]))


def shift(n):
    S = zeros(n)
    for i in range(n):
        S[(i + 1) % n, i] = 1
    return S


def matrix_trace():
    # Independent rational trace on Q[C5] tensor exterior square of Q[C4].
    # Symmetric Laurent operators preserve the antisymmetric subspace.
    U, V = shift(5), shift(4)
    x = kronecker_product(U, eye(16))
    a = kronecker_product(eye(5), V, eye(4))
    b = kronecker_product(eye(5), eye(4), V)
    embed = zeros(16, 6)
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        embed[4 * i + j, k] = 1
        embed[4 * j + i, k] = -1
    embed = kronecker_product(eye(5), embed)
    assert embed.T * embed == 2 * eye(30)

    def restrict(A):
        M = embed.T * A * embed / 2
        assert embed * M == A * embed
        return M

    def pair(y):
        return y * x.T - 5 * eye(80) + 6 * x * y.T

    D = restrict(2 * eye(80) - a * b.T - b * a.T)
    assert D.det() != 0
    H = Rational(80, 6) * D.inv() * restrict(pair(a) * pair(b))
    insertion = restrict(a**2 * b**2)
    assert insertion**2 == eye(30)
    assert insertion * H == H * insertion
    shifted = insertion * H
    assert shifted**2 == H**2
    plus = (eye(30) + insertion) / 2
    minus = eye(30) - plus
    assert plus.rank() == 10 and minus.rank() == 20
    for m, (pos, neg) in enumerate(regular_pairs()):
        assert (plus * H**m).trace() == pos and (minus * H**m).trace() == neg
        assert (shifted**m).trace() == pos + (-1) ** m * neg
        print(
            "genus",
            m + 1,
            "positive",
            pos,
            "negative",
            neg,
            "shifted",
            pos + (-1) ** m * neg,
        )
    assert shifted.trace() == -2900
    print("Rational exterior-square calculation and Laurent root sums agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    exponents()
    matrix_trace()
