"""Derive the orthogonal and tangent polynomials directly from cycle integrals."""

from functools import cache
from math import factorial

import sympy as sp

x = sp.Symbol("x")
rank, dim = sp.symbols("N d")
f2, f4, f6 = sp.symbols("f2 f4 f6")
p2, p4, p6 = sp.symbols("p2 p4 p6")


@cache
def convolution(n):
    """n powers of the mean-zero periodic inverse derivative on the circle."""
    if n == 1:
        return sp.S.Half - x
    antiderivative = sp.integrate(convolution(n - 1), x)
    return sp.expand(antiderivative - sp.integrate(antiderivative, (x, 0, 1)))


def moment(n):
    if n == 1:
        return sp.S.Zero
    return convolution(n).subs(x, 0)


def mul(a, b):
    assert len(a) == len(b)
    return [
        sp.expand(sum(a[j] * b[i - j] for j in range(i + 1))) for i in range(len(a))
    ]


def exponential(a):
    """Formal series, constant term of input zero."""
    assert not a[0]
    b = [sp.S.One]
    for i in range(1, len(a)):
        b.append(sp.expand(sum(j * a[j] * b[i - j] for j in range(1, i + 1)) / i))
    return b


def character_wheel():
    # The logarithm is obtained by counting labelled oriented cycles.
    p = [5, 0, p2, 0, p4, 0, p6]
    air = exponential([0] + [moment(k) * p[k] / k for k in range(1, 7)])
    assert air[2] == -p2 / 24
    assert air[4] == p4 / 2880 + p2**2 / sp.Integer(1152)
    assert air[6] == -p6 / 181440 - p2 * p4 / 69120 - p2**3 / sp.Integer(82944)
    tangent = [sp.Rational(4), 0, p2 / 2, 0, p4 / 24, 0, p6 / 720]
    adjoint = [dim, 0, 15 * f2, 0, f4 + f2**2 / 8, 0, f2 * f4 / 48]
    closed = 720 * mul(air, tangent)[6]
    raw = sp.expand(360 * mul(air, adjoint)[6] + closed)
    assert raw.coeff(p6) == (496 - dim) / 504
    expected = (
        sp.Rational(15, 2) * (f2 - 2 * p2) * (f4 - f2 * p2 / 4 + p4 / 4 + p2**2 / 8)
    )
    assert not sp.expand(raw.subs(dim, 496) - expected)
    print("integrated cycle values", *(moment(i) for i in range(2, 7)))
    print("closed", closed)
    print("single sixth power", raw.coeff(p6))
    for n in range(0, 7, 2):
        print(
            "vector degree",
            n,
            sp.expand(raw.subs(dim, 496).subs({f2: f2 * x**2, f4: f4 * x**4})).coeff(
                x, 6 - n
            ),
        )
    print("factorization", sp.factor(expected))


def exterior_sum(d, n, p):
    # Adams operations followed by the Newton recursion for the characters
    # of the exterior powers of T, then quotient by the divergence.
    exterior = [[1] + [0] * n]
    constrained = exterior[0]
    answer = [0] * (n + 1)
    for r in range(1, d):
        a = [0] * (n + 1)
        for j in range(1, r + 1):
            adams = [
                sp.Rational(j**k, factorial(k)) * power for k, power in enumerate(p)
            ]
            part = mul(exterior[r - j], adams)
            a = [u + (-1) ** (j - 1) * v for u, v in zip(a, part)]
        exterior.append([sp.expand(v / r) for v in a])
        constrained = [v - u for v, u in zip(exterior[r], constrained)]
        if r % 2:
            answer = [v + u for v, u in zip(answer, constrained)]
    return answer


def generic(d):
    n = d + 1
    p = [d, 0] + [sp.Symbol(f"p{i}") for i in range(2, n + 1)]
    f = [rank] + [0 if i % 2 else sp.Symbol(f"f{i}") for i in range(1, n + 1)]
    c = [sp.Rational(1, factorial(i)) * v for i, v in enumerate(f)]
    log = [0] + [moment(i) * p[i] / i for i in range(1, n + 1)]
    td = exponential(log)
    virtual = exterior_sum(d, n, p)
    adj = [(a - 2**j * b) / 2 for j, (a, b) in enumerate(zip(mul(c, c), c))]
    answer = sp.expand(mul(td, [a + b for a, b in zip(adj, virtual)])[n] / 2)
    # This equality is modulo the rank-d determinant relation. Newton's
    # e_{d+1}=0 must be imposed even though the power sums are formal.
    determinant = exponential(
        [0] + [(-1) ** (i - 1) * p[i] / sp.Integer(i) for i in range(1, n + 1)]
    )[n]
    orientifold = exponential(
        [v * (sp.Rational(1, 2**i) - sp.S.Half) for i, v in enumerate(log)]
    )
    brane = mul(exponential([sp.S.Half * v for v in log]), c)
    charge = [sp.expand(a - 2**d * b) for a, b in zip(brane, orientifold)]
    difference = sp.expand(answer - mul(charge, charge)[n] / 4)
    scale = sp.expand(difference.coeff(p[-1]) / determinant.coeff(p[-1]))
    assert sp.expand(difference - scale * determinant) == 0
    assert charge[0] == rank - 2**d
    assert (
        sp.expand(answer.coeff(f[-1]) - (rank - 2**d) / sp.Integer(2 * factorial(n)))
        == 0
    )
    # Independent test of logarithmic characteristic series for one root.
    a = x / (2 * sp.sinh(x / 2))
    b = (x / 4) / sp.tanh(x / 4)
    assert sp.series(sp.log(a), x, 0, n + 1).removeO().expand() == sum(
        moment(i) * x**i / i for i in range(1, n + 1)
    )
    assert sp.series(sp.log(b), x, 0, n + 1).removeO().expand() == sum(
        (sp.Rational(2, 2**i) - 1) * moment(i) * x**i / i for i in range(1, n + 1)
    )
    if d == 5:
        z = [sp.expand(v.subs(rank, 32)) for v in charge]
        assert z[2] == f2 / 2 - p2
        assert z[4] == f4 / 24 - p2 * f2 / 96 + p4 / 96 + p2**2 / 192
        print("D9 and O9 charge degrees 0,2,4", z[0], z[2], z[4])
    print("complex dimension", d, "rank", 2**d, "determinant remainder", scale)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    character_wheel()
    for d in range(3, 12, 2):
        generic(d)
