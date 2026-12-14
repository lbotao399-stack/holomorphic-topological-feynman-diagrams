"""Independent probes for the first nonlinear critical branch and analytic gap."""

from fractions import Fraction as F
from math import prod
import sympy as S
import json


def critical():
    z, x, a, b, c, u = S.symbols("z x a b c u")
    den = z**4 - z
    num = -a * z / 3 - b * z**2 + c * (1 - 4 * z**3) + u / 3
    deriv = S.expand(S.diff(num, z) * den - num * S.diff(den, z))
    assert not S.expand(
        deriv
        - a * z**4
        - b * z**2 * (2 * z**3 + 1)
        - c * (2 * z**3 + 1) ** 2
        + u * (4 * z**3 - 1) / 3
    )
    poly = S.Poly(S.discriminant(num - x * den, z) / S.discriminant(den, z), x)
    assert poly.degree() == 6 and poly.LC() == 1
    coeff = poly.all_coeffs()
    sums = [S.Integer(6)]
    for n in range(1, 9):
        sums.append(
            S.expand(
                -sum(coeff[r] * sums[n - r] for r in range(1, min(6, n - 1) + 1))
                - (n * coeff[n] if n <= 6 else 0)
            )
        )
    Q = lambda p: S.diff(p, a, c) - S.diff(p, b, 2)
    for n in range(8):
        assert not S.expand(Q(sums[n + 1]) - (n + 1) * S.diff(sums[n], u))
    receipt = []
    for s in [(2, 3, 5, 0), (3, 7, 2, 1), (17, 2, 9, -2)]:
        subs = dict(zip((a, b, c, u), s))
        w = deriv.subs(subs)
        assert S.degree(w, z) == 6 and S.discriminant(w, z)
        op = S.rem(num.subs(subs) * S.invert(den, w, z), w, z)
        M = S.Matrix.hstack(
            *(
                S.Matrix(
                    [S.expand(S.rem(op * z**j, w, z)).coeff(z, k) for k in range(6)]
                )
                for j in range(6)
            )
        )
        P = M.charpoly(x).as_expr()
        assert not S.expand(P - poly.as_expr().subs(subs))
        d = S.discriminant(P, x)
        assert d
        assert all(S.trace(M**n) == p.subs(subs) for n, p in enumerate(sums))
        receipt.append(
            dict(
                parameters=s,
                discriminant=str(d),
                roots_power_sum_eight=str(S.trace(M**8)),
            )
        )
    return receipt


def gap(count, d):
    # A/B is the proposed logarithmic derivative. Compute its series by exact division.
    t = S.symbols("t")
    c = count + 1
    K = count * (d + 1)
    B = prod((1 + j * t) ** (d + 1) for j in range(1, count + 1))
    lam = F(c) * F(B.subs(t, -S.Rational(1, c))) * (-c) ** (K - 1)
    A, r = S.div(c * B - lam * t ** (K - 1), 1 + c * t, t)
    assert not r
    a, b = [tuple(F(S.expand(v).coeff(t, i)) for i in range(K + 1)) for v in [A, B]]
    assert a[K - 1] == b[K]
    y = [F(1)]
    for k in range(K):
        y.append(
            (
                sum(a[k - j] * v for j, v in enumerate(y))
                - sum(j * b[k - j + 1] * v for j, v in enumerate(y))
            )
            / (k + 1)
        )
    assert y[1] == c and not any(y[2:K]) and K * y[K] == -lam
    return dict(points=count, order=d, degree=K, error=str(y[K]))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                critical=critical(),
                gaps=[
                    gap(i, d) for i in range(1, 6) for d in range(5) if i * (d + 1) >= 2
                ],
            ),
            indent=1,
        )
    )
