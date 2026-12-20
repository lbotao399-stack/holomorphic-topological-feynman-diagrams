"""Complete genus-two Bethe character by integral elimination and exact polynomial traces.

Dependencies: SymPy and python-flint. See characters.md for the interpolation proof.
"""

from flint import fmpq_poly
from sympy import Poly, Rational, cancel, expand, rem, subresultants, symbols


def setup():
    v, t, S, A, C, P = symbols("v t S A C P")
    x = t**4
    D = v * v - A * x * v + P * x * x
    N = v * v - C * x * v + P * x * x
    Q = v**4 * N - D
    pair = v * v - S * v + t**5

    def coefficients(f):
        g = rem(f, pair, v)
        return g.coeff(v, 1), g.coeff(v, 0)

    linear, constant = coefficients(Q)
    lower = subresultants(linear, constant, S)
    l = lower[-2]
    resultant = Poly(lower[-1], t)
    assert resultant.degree() == 78
    assert resultant.nth(78) == P and resultant.nth(37) == P**4
    assert all(not resultant.nth(i) for i in range(37))
    p = Poly(cancel(resultant.as_expr() / t**37), t, A, C, P)
    terms = p.terms()
    assert max(a + c for (i, a, c, k), _ in terms) == 4
    assert all(a + c <= min(i, 41 - i) for (i, a, c, k), _ in terms)
    edge = [i for (i, a, c, k), _ in terms if a + c == 4]
    assert min(edge) == 4 and max(edge) == 37
    print("Resultant t^37 p. Degree 41, endpoint coefficients P^4 and P.")
    print("Exponents at total flavour degree four:", sorted(set(edge)))

    def table(expr):
        return Poly(expr, S, t, A, C, P).terms()

    T = v * (D.diff(v) - v**4 * N.diff(v))
    tables = [
        table(e)
        for e in [
            p.as_expr(),
            l.coeff(S, 1),
            l.coeff(S, 0),
            linear,
            constant,
            *coefficients(D),
            *coefficients(T),
        ]
    ]
    return tables


def trace(tables, A, C, P):
    def specialize(table):
        values = {}
        for (j, k, a, c, d), val in table:
            if j not in values:
                values[j] = fmpq_poly()
            values[j][k] += int(val) * A**a * C**c * P**d
        return values

    data = [specialize(table) for table in tables]
    p, b, c = (d[0] for d in data[:3])
    assert p.degree() == 41 and p.gcd(p.derivative()).degree() == 0

    def inverse(a):
        g, _, u = p.xgcd(a)
        assert g == 1 and a * u % p == 1
        return u % p

    S = -c * inverse(b) % p
    t = fmpq_poly([0, 1])
    x = t**4
    product = t**5

    def evaluate(d):
        h = fmpq_poly()
        for i in range(max(d), -1, -1):
            h = (h * S + d.get(i, 0)) % p
        return h

    assert not evaluate(data[3]) and not evaluate(data[4])
    D = tuple(evaluate(item) for item in data[5:7])
    T = tuple(evaluate(item) for item in data[7:])

    # For two affine remainders a(v),b(v) return a(v)b(w)+a(w)b(v).
    def symmetric(a, b):
        f, g = a
        j, k = b
        return (2 * f * j * product + (f * k + g * j) * S + 2 * g * k) % p

    assert symmetric(D, D).gcd(p).degree() == 0
    num = (-3 * symmetric(T, T) - 8 * symmetric(T, D) + 80 * symmetric(D, D)) / 2
    den = P * x * x * product**2 * (4 * product - S * S)
    weight = num * inverse(den) % p
    assert weight.gcd(p).degree() == 0
    return ((weight * p.derivative()) % p)[40] / p[41]


def character(u, v):
    return (
        -33 * (u**4 + v**4)
        + 42 * u * v * (u**2 + v**2)
        - 9 * u * u * v * v
        + 35 * (u * u + v * v)
        - 674 * u * v
        - 510
    )


def run():
    tables = setup()
    total = 0
    for M in range(1, 6):
        count = 0
        for i in range(11):
            for j in range(11 - i):
                u, v = 3 + i, 15 + j
                observed = trace(tables, M * u, M * v, M * M)
                assert observed == character(u, v)
                count += 1
        assert count == 66
        total += count
        print("M^5 =", M**5, "triangular interpolation nodes", count)
    print(
        "Genus two:",
        total,
        "rational traces,",
        41 * total,
        "simple unordered solutions",
    )
    u, v = symbols("u v")

    def char2(z):
        return z * z - 1

    def char3(z):
        return z**3 - 2 * z

    def char4(z):
        return z**4 - 3 * z**2 + 1

    result = (
        -33 * (char4(u) + char4(v))
        + 42 * (char3(u) * v + u * char3(v))
        - 9 * char2(u) * char2(v)
        - 73 * (char2(u) + char2(v))
        - 506 * u * v
        - 581
    )
    assert expand(result - character(u, v)) == 0
    z = symbols("z")
    assert expand(character(5 / z, 5 / z)).subs(z**2, 6) == Rational(-34445, 12)
    print("Weyl characters and reciprocal specialization agree with the branch limits")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    run()
