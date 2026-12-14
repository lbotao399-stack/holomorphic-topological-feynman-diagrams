"""Two-vertex current density, moment recurrence and sharp angular rank."""

from functools import cache
from math import comb
import json
import sympy as s
import pair

c = pair.c
f = 1 - c * c
zero = s.zeros(4, 1)


def reduce_vector(x):
    return x.applyfunc(s.cancel)


def derivative(x):
    # Basis 1, pi^2-3a^2, a/sin(theta), (pi^2*a-a^3)/sin(theta).
    q, u, v, w = x
    return reduce_vector(
        x.diff(c) + s.Matrix((v / f, w / f, -6 * u + c * v / f, c * w / f))
    )


@cache
def triangle(n, lower):
    """Integral of D times L^n (lower=True) or M^n over L>M."""
    if n == 0:
        return s.Matrix((-1, (2 / f - 1) / 3, -2 * c, 2 * c / (3 * f)))
    old = triangle(n - 1, lower)
    log = (
        (1 - s.harmonic(n + 1)) / (n * (n + 1)) if lower else -1 / s.Integer(n + 1) ** 2
    )
    boundary = s.Matrix((0, -s.Rational(2, 3), 0, 0)) / ((n + 1) * (n + 2))
    correction = boundary - c * derivative(old) / 2 - s.Matrix((log, 0, 0, 0))
    return reduce_vector((n * old + (1 if lower else -1) * correction) / (n + 1))


@cache
def integral(i, j):
    if j == 0:
        return reduce_vector(triangle(i, True) + triangle(i, False))
    return reduce_vector(
        ((i + j + 1) * integral(i, j - 1) - (i + 2) * integral(i + 1, j - 1)) / (j + 1)
    )


def moments(jets):
    i, j, k, l = jets
    return reduce_vector(
        sum(
            (
                (-1) ** (r + t) * comb(j, r) * comb(l, t) * integral(i + r, k + t)
                for r in range(j + 1)
                for t in range(l + 1)
            ),
            zero,
        )
    )


def density():
    L, M, a, b, x, y, r = s.symbols("L M a b x y r", positive=True)
    l, m = s.symbols("lambda mu")
    d = 1 - a - b
    G = s.Matrix([l + a * (m - l), m + b * (l - m), a, b])
    assert s.simplify(G.jacobian([l, m, a, b]).det() - d) == 0
    A, B = x * (1 - y) / (1 - x * y), y * (1 - x) / (1 - x * y)
    assert (
        s.cancel(
            s.Matrix([A, B]).jacobian([x, y]).det() / (1 - A - B) - 1 / (1 - x * y) ** 2
        )
        == 0
    )
    assert s.cancel(A * B / ((1 - A) * (1 - B)) - x * y) == 0
    inv = {l: L + x * (L - M) / (1 - x), m: M - y * (L - M) / (1 - y), a: A, b: B}
    assert all(not s.cancel(F.subs(inv) - w) for F, w in zip(G, (L, M, A, B)))
    # Euler derivatives in r, r=square of the root variable.
    h = s.symbols("h")
    F = s.acos(-h) ** 2 / 2
    assert not s.simplify((h * F.diff(h) + h * h * F.diff(h, 2)) - (F.diff(h, 2) - 1))
    assert not s.simplify(r * s.diff(s.log(1 - r), r) + r / (1 - r))
    return True


def compare():
    # Direct triangle weighted moments, with c^n from F'' in pair.py.
    # The first four derivatives compare the four rational-function entries
    # against independent exact integrated Taylor coefficients.
    pi = s.pi
    basis = s.Matrix([1, pi**2 / 4, pi / 2, 3 * pi**3 / 8])
    fs = [pi**2 / 8, pi / 2, s.S(1) / 2]
    for k in range(1, 4):
        fs.append(k * k * fs[k] / ((k + 1) * (k + 2)))
    tests = 0
    for n in range(5):
        for i in range(n + 1):
            j = n - i
            assert reduce_vector(integral(i, j) - integral(j, i)) == zero
            if j == 0 and n % 2:
                assert (
                    reduce_vector(
                        sum(
                            (
                                comb(n, k) * (-1) ** k * integral(k, 0)
                                for k in range(n + 1)
                            ),
                            zero,
                        )
                        - integral(n, 0)
                    )
                    == zero
                )
            T = integral(i, j)
            W = pair.weights((i, 0, j, 0))
            for k in range(5):
                if k == 0:
                    other = -sum(z * pair.right(p, q) for (p, q), z in W.items())
                else:
                    v = s.Rational(k, 2)
                    other = (
                        k
                        * k
                        * fs[k]
                        * sum(
                            z
                            * (
                                pair.moment(p, q, v - 1)
                                - 2 * pair.moment(p, q, v)
                                + pair.moment(p, q, v + 1)
                            )
                            for (p, q), z in W.items()
                        )
                    )
                assert not s.expand(T.subs(c, 0).dot(basis) / s.factorial(k) - other)
                tests += 1
                if k < 4:
                    T = derivative(T)
    return tests


def check():
    assert density()
    t = compare()
    I = [integral(i, 0) for i in range(0, 9, 2)]
    A = s.Matrix.hstack(*I)
    D = s.factor(A[:, 0:4].det(method="domain-ge"))
    E = s.factor(A.extract(range(4), (0, 1, 2, 4)).det(method="domain-ge"))
    x = s.Symbol("x")
    P = 800 * x**4 + 7103 * x**3 + 15550 * x**2 + 8964 * x - 512
    assert not s.cancel(
        D - c**2 * P.subs(x, 4 * c * c - 2) / (3200601600000 * (c * c - 1) ** 5)
    )
    assert s.Poly(P, x, modulus=31).is_irreducible
    assert (
        s.Poly(s.gcd(D.as_numer_denom()[0], E.as_numer_denom()[0]), c).monic().as_expr()
        == c * c
    )
    assert A.subs(c, 0).rank() == 2
    return dict(
        taylor_tests=t,
        det_0246=str(D),
        det_0248=str(E),
        gcd="c**2",
        basis="1, pi^2-3a^2, a/s, (pi^2 a-a^3)/s",
        powers={2 * n: [str(s.factor(u)) for u in v] for n, v in enumerate(I)},
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
