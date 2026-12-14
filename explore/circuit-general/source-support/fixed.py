"""The first nonzero degree spans all tetrahedron products at fixed charges."""

from math import comb, isqrt
from fractions import Fraction as F
import json

import sympy as S
from glue import tetra, kernel


def channels():
    x = S.Symbol("x")
    # Rows give rational and zeta(3) coefficients in order.
    p = S.Matrix([[171 * x**2 - 136, 108 * (1 - x**2)]]) / 151200
    z = x * (x**2 - 1) * S.Matrix([[781, -648]]) / 1814400
    e = S.zeros(1, 2)
    rows = []

    def value(word):
        return S.Matrix([kernel.evaluate(E, s, word)])

    for i in range(-2, 3):
        E, s = tetra(i)
        r = 1 + 2 * i

        def diff(word):
            return (
                value([(1, word), (0, 1)])
                - value([(2, word), (0, 1)])
                - value([(3, word), (0, 1)])
            )

        P = value([(3, 0)])
        M = diff(0)
        # Constants may be dropped since the bare moment vanishes.
        W = value([(1, 1)]) - value([(2, 1)]) - value([(3, 1)])
        assert P == p.subs(x, r) and M == z.subs(x, r)
        e += W * S.prod(
            (x - 1 - 2 * j) / S.Integer(2 * i - 2 * j) for j in range(-2, 3) if i != j
        )
        rows.append(
            dict(i=i, P=list(map(str, P)), M=list(map(str, M)), W=list(map(str, W)))
        )
    h = 20 * p
    D = 60 * z
    B = S.expand(12 * e - 36 * z)
    common = -x * (x**2 - 1) / 60480
    assert S.expand(h.col_join(B).det() - common * (3 * x**2 - 1)) == 0
    assert S.expand(h.col_join(D).det() - common * (7 * x**2 - 1)) == 0
    return dict(
        nodes=rows,
        H=list(map(str, h.applyfunc(S.factor))),
        B=list(map(str, B.applyfunc(S.factor))),
        D=list(map(str, D.applyfunc(S.factor))),
    )


def binomial():
    roots = []
    for q in range(1, 21):
        r = F(q + 3, 3 * q + 21)
        if all(isqrt(j) ** 2 == j for j in (r.numerator, r.denominator)):
            roots.append(q)
    assert roots == [9] and 16 * 21**3 < 20**4
    m = S.Symbol("m")
    num = 9**3 * S.prod(4 * m + i for i in range(2, 6))
    den = 8**4 * (m + 2) * S.prod(3 * m + i for i in range(1, 4))
    coeff = S.Poly((num - den).subs(m, m + 7), m).all_coeffs()
    assert all(c > 0 for c in coeff)
    assert comb(29, 8) * 9**21 * 2 > 3 * 8**29

    def row(m, k, q):
        vals = [comb(4 * m + 1, j) * (-q) ** (k - j) for j in range(k + 1)]
        return sum(vals), sum(v * (k - j) for j, v in enumerate(vals))

    small = [(-1) ** m * row(m, m, 9)[0] for m in (1, 3, 5)]
    assert small == [4, 92, 144]
    assert row(2, 1, 9) == (0, -9)
    tests = []
    for n in range(1, 101):
        for k in range(1, n + 1):
            a, b = row(n, k, 9)
            assert a or (k < n and b)
            if not a:
                tests.append([n, k])
    return dict(
        roots=roots, tail_growth=list(map(int, coeff)), small=small, fallback=tests
    )


def main():
    print(json.dumps(dict(channels=channels(), binomial=binomial()), indent=1))


if __name__ == "__main__":
    main()
