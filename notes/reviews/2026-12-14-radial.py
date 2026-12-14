"""Two low angular jets by direct beta integration after differentiating both Jacobi polynomials."""

import sympy as s
import json

u = s.Symbol("u")
R = s.Rational


def ratio(x, y):
    # Gamma(x+1)/Gamma(y+1) at integral difference
    k = int(s.expand(x - y))
    return s.rf(y + 1, k) if k >= 0 else 1 / s.rf(x + 1, -k)


def coeff(b, d, p):
    k = p + 1
    a = 2 + R(b + d, 2)
    m = u - a
    v = lambda t: (t + 1) * (t + 3) / 3 if b == 0 else (t + 4) * (2 * t + 5) / 6
    c = 0
    for j in range(k - d + 1):
        for h in range(j + 1):
            c += (
                (-1) ** (d + h)
                * s.binomial(k, d + j)
                * s.ff(m + 3, h)
                / s.factorial(h)
                * s.ff(m + b, j - h)
                / s.factorial(j - h)
                * ratio(m + k + 3 - h, m - j)
                * ratio(m + d + b + h, m + 3 + b)
                * ratio(2 * m + 3 + b - j, 2 * m + d + b + k + 4)
            )
    return s.cancel(c * (-1) ** b * (1 + (d != 0)) * v(m) * v(m + d)), a


def row(p):
    totals = s.zeros(10, 1)
    for b in (0, 1):
        for d in range(p + 2):
            f, a = coeff(b, d, p)
            P, Q = s.fraction(f)
            top = s.div(P, Q, u)[0]
            c, e = top.coeff(u, 3), top.coeff(u, 1)
            assert s.expand(top - c * u**3 - e * u) == 0
            r = l = logs = 0
            q = top
            for y, k in s.roots(Q, u).items():
                assert k == 1
                z = P.subs(u, y) / s.diff(Q, u).subs(u, y)
                r += z
                q += z / (u - y)
                x = a - y
                assert x > 0 and (2 * x).is_integer
                while x > 1:
                    x -= 1
                    l -= z / x
                if x < 1:
                    logs += 2 * z
            assert s.cancel(q - f) == 0
            k = d * d - b
            part = (
                k * k * c / 64
                - k * e / 8
                - c * s.bernoulli(4, a) / 4
                - e * s.bernoulli(2, a) / 2
            )
            totals += s.Matrix(
                [
                    c,
                    4 * e - k * c,
                    r,
                    d * d * c,
                    d**4 * c,
                    d * d * (2 * e - k * c),
                    logs,
                    part,
                    l,
                    part + l,
                ]
            )
    assert all(x == 0 for x in totals[:7])
    assert totals[-1] == R(1, 36 * (1 + p))
    return list(map(str, totals))


print(json.dumps([row(p) for p in (0, 1)], indent=2))
