"""Exact Jacobi, harmonic sums and cutoff-ratio checks for the gauge bubble."""

import json
from functools import lru_cache
from math import comb

from sympy import (
    Poly,
    Rational as Q,
    S,
    apart,
    bernoulli,
    cancel,
    factorial,
    fraction,
    jacobi,
    symbols,
)

x, m, u = symbols("x m u")


def norm(b, t):
    return (t + 1) / ((t + 4) * (2 * t + 5)) if b else 1 / (2 * t + 4)


def v(b, t):
    return (t + 4) * (2 * t + 5) / 6 if b else (t + 1) * (t + 3) / 3


@lru_cache(None)
def polynomial(b, t):
    return Poly(jacobi(t, 3, b, 2 * x - 1), x)


def integrate(poly):
    return sum(coef / (degree + 1) for (degree,), coef in poly.terms())


def eigen_checks():
    # Find K types directly in the interlacing branching rule.
    rows = []
    for j in range(10):
        for q in range(4):
            i1, i2, i3 = [j + int(a < q) for a in range(3)]
            got = []
            for second in range(i2, i1 + 1):
                for third in range(i3, i2 + 1):
                    first = 4 * j + 2 - second - third
                    if first >= i1:
                        got.append((first - second, second - third, third))
            expected = []
            if q in (0, 1):
                expected.append((j + 2, 0, j))
            if q in (1, 2):
                expected.append((j, 1, j))
            if j >= 1 and q in (2, 3):
                expected.append((j - 1, 0, j + 1))
            assert got == expected
            for a, b, c in got:
                index = min(a, c)
                parity = 1 - b
                dim = Q(
                    (a + 1)
                    * (b + 1)
                    * (c + 1)
                    * (a + b + 2)
                    * (b + c + 2)
                    * (a + b + c + 3),
                    12,
                )
                eig = 3 + Q(
                    3 * a * a
                    + 4 * b * b
                    + 3 * c * c
                    + 4 * a * b
                    + 2 * a * c
                    + 4 * b * c
                    + 12 * a
                    + 16 * b
                    + 12 * c,
                    4,
                )
                assert eig == 2 * (index + 2 + Q(parity, 2)) ** 2 - Q(parity, 2)
                assert dim == 3 * (1 + b) * v(parity, S(index)) * comb(index + 3, 3)
                rows.append((a, b, c, q))
    return len(rows)


def moments():
    count = 0
    for b in range(2):
        w = Poly(x**b * (1 - x) ** 3, x)
        for j in range(12):
            a = polynomial(b, j)
            assert a.eval(1) == comb(j + 3, 3)
            assert integrate(a * a * w) == norm(b, S(j))
            wh = Poly(x / 3 if b else (1 + x) / 6, x)
            assert integrate(a * wh) == v(b, S(j)) * norm(b, S(j))
            count += 1

    # Fit the test correlation from simplex moments.
    def simplex(i, j):
        return 6 * factorial(i) * factorial(j) / factorial(i + j + 3)

    t = Poly((11 * (1 + x * x) + 2 * x) / 5040, x)
    assert t.eval(1) == simplex(2, 2)
    assert integrate(t * Poly(3 * (1 - x) ** 2, x)) == simplex(1, 1) ** 2
    assert 3 * t.diff().eval(1) == 2 * simplex(2, 1) - 4 * simplex(2, 2)
    c = (Poly(x, x) * t.diff()).diff()
    assert c == Poly((22 * x + 1) / 2520, x)
    assert 6 * integrate(Poly((1 - x) ** 4, x) * c) == Q(1, 450)
    assert integrate(c) / 6 == Q(1, 1260)
    return count


def band(b, p):
    # Iterate multiplication by 1-x, including formal shifted labels.
    # A path m -> m-1 -> m at m=0 has a zero upward coefficient.
    coeff = {0: S.One}
    for _ in range(p + 1):
        out = {}
        for i, y in coeff.items():
            t = m + i
            up = (t + 1) * (t + 4 + b) / ((2 * t + 4 + b) * (2 * t + 5 + b))
            diag = (1 + (b * b - 9) / ((2 * t + 3 + b) * (2 * t + 5 + b))) / 2
            down = (t + 3) * (t + b) / ((2 * t + 3 + b) * (2 * t + 4 + b))
            for d, z in ((i + 1, -up), (i, 1 - diag), (i - 1, -down)):
                out[d] = out.get(d, 0) + y * z
        coeff = out
    for d in range(3):
        f = cancel(
            (-1) ** b
            * (1 if d == 0 else 2)
            * v(b, m)
            * v(b, m + d)
            * norm(b, m + d)
            * coeff.get(d, 0)
        )
        for i in range(9):
            w = Poly(x**b * (1 - x) ** (p + 4), x)
            raw = integrate(w * polynomial(b, i) * polynomial(b, i + d))
            assert (
                f.subs(m, i)
                == (-1) ** b * (1 if d == 0 else 2) * v(b, S(i)) * v(b, S(i + d)) * raw
            )
        yield d, f


def harmonic(t):
    logcoef = 0
    if not t.is_integer:
        assert (t - Q(1, 2)).is_integer
        logcoef = 2
    assert t > 0
    rat = 0
    while t > 1:
        t -= 1
        rat -= 1 / t
    return rat, logcoef


def check(p):
    rows = []
    vanishing = [0] * 7
    const = rat = 0
    for b in range(2):
        for d, f in band(b, p):
            a = 2 + Q(b + d, 2)
            k = d * d - b
            g = apart(f.subs(m, u - a), u)
            c3, c1 = g.coeff(u, 3), g.coeff(u, 1)
            rest = g - c3 * u**3 - c1 * u
            const += (
                k * k * c3 / 64
                - k * c1 / 8
                - c3 * bernoulli(4, a) / 4
                - c1 * bernoulli(2, a) / 2
            )
            vanishing[0] += c3
            vanishing[1] += 4 * c1 - k * c3
            vanishing[2] += d * d * c3
            vanishing[3] += d**4 * c3
            vanishing[4] += d * d * (2 * c1 - k * c3)
            parts = []
            for term in rest.as_ordered_terms():
                if not term:
                    continue
                num, den = fraction(term)
                assert not num.has(u) and Poly(den, u).degree() == 1
                z = num / den.diff(u)
                y = den.subs(u, 0) / den.diff(u)
                assert cancel(term - z / (u + y)) == 0
                r, l = harmonic(a + y)
                rat += z * r
                vanishing[5] += z
                vanishing[6] += z * l
                parts.append([str(z), str(y)])
            rows.append(dict(b=b, d=d, c3=str(c3), c1=str(c1), z_y=parts))
    assert vanishing == [0] * 7
    assert const + rat == Q(1, 36 * (p + 1))
    return dict(
        p=p,
        terms=rows,
        polynomial=str(const),
        simple_fractions=str(rat),
        W=str(6 * (const + rat)),
        vanishing_sums=[int(z) for z in vanishing],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                branching=eigen_checks(),
                jacobi_moments=moments(),
                integrated_band_checks=2 * 2 * 3 * 9,
                jets=[check(p) for p in range(2)],
                test=dict(first_exponential="1/450", uncut="1/1260", combined="1/420"),
            ),
            sort_keys=True,
            indent=2,
        )
    )
