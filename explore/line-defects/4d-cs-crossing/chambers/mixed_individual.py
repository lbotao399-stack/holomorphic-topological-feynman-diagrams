"""Rational checks of the extreme chambers and period reduction."""

from functools import cache
from itertools import combinations
from math import comb, factorial
import json
from flint import fmpq_poly, fmpq
import sympy as h

A, b, c, q, z, l, m, U, V, u, w = h.symbols("A b c q z l m U V u w")
s2 = 1 - c * c


def check(*zeros):
    for f in zeros:
        assert h.cancel(f) == 0, f


def face():
    M = h.Matrix(
        [
            [z + A * A, -l - m * A * b, -m * A],
            [-l - m * A * b, 1 + b * b, b],
            [-m * A, b, 1],
        ]
    )
    E = z - l * l + (1 - m**2) * A * A
    D = (z + A * A) * (1 + b * b) - (l + m * A * b) ** 2
    check(M.det() - E, *(M.adjugate()[0, :] - h.Matrix([[1, l, m * A - l * b]])))
    check(
        *(
            M.minor_submatrix(i, i).det() - f
            for i, f in enumerate([1, z + (1 - m * m) * A**2, D])
        )
    )
    d = l + m * A * b
    # phi derivative after multiplying by sqrt(D).
    check(
        d.diff(A) - d * A / (z + A * A) - (m * b * z - l * A) / (z + A * A),
        d.diff(l) - 1,
    )
    # Jacobian after removing parameter-dependent walls.
    a, k, r = h.symbols("a k r")
    tau = z - 1
    n = r / (1 + tau * a * k)
    for u0, w0 in [(b, n / b), (n / b, b)]:
        raw = h.Matrix([u0 * (1 + tau * a), w0 * (1 + tau * k), u0, w0])
        J = raw.jacobian([a, k, r, b])
        check(
            J.det(method="domain-ge") ** 2
            - (tau * tau * n / (b * (1 + tau * a * k))) ** 2,
            (1 - u0 * w0) * tau - (raw[0] - u0) * (raw[1] - w0) - tau * (1 - r),
        )
    return 3


def gaussian(order=12):
    """Expand boundary integrand before any matrix inverse, in two free couplings."""
    r = h.Symbol("r", positive=True)  # r^2=z+A^2
    # B slope b=4/3, 3/4, 12/5. Raw and expanded formulas have the
    # same common factor A^j/r^(i+j) in nonconstant bidegree i,j.
    ang = [h.pi / 2, h.S.One]
    for d in range(1, order):
        ang.append(d * ang[d - 1] / (d + 1))
    cases = 0
    for b0 in [h.Rational(4, 3), h.Rational(3, 4), h.Rational(12, 5)]:
        s = h.sqrt(1 + b0 * b0)

        def gamma(p):
            return h.gamma(h.Rational(p, 2))

        @cache
        def moment(i, j):
            if min(i, j) < 0:
                return 0
            if i > 0:
                wall = b0 ** (j + 1) * gamma(i + j) / (2 * s ** (i + j))
                axis = gamma(j + 1) / 2 if i == 1 else 0
                return ((i - 1) * moment(i - 2, j) + axis - wall) / 2
            if j > 0:
                return (
                    (j - 1) * moment(0, j - 2) + b0 ** (j - 1) * gamma(j) / (2 * s**j)
                ) / 2
            return h.atan(1 / b0) / 2

        def raw(i, j):
            if min(i, j) < 0:
                return 0
            return (
                2 ** (i + j)
                * gamma(i + j + 2)
                * moment(i, j)
                / (2 * factorial(i) * factorial(j))
            )

        for d in range(order + 1):
            for i in range(d + 1):
                j = d - i
                # Terms with l^2 or m^2 involve lower powers of r,A before
                # common scaling. For i-2 and j-2 the r^2 factors agree.
                left = 2 * (raw(i, j) - raw(i - 2, j) - raw(i, j - 2))
                if not d:
                    right = moment(0, 0)
                else:
                    a = ang[d - 1] / 2
                    right = a if i == 1 else 0
                    if j:
                        right += a * comb(d - 1, i) * b0 ** (j - 1) / s**d
                    if i:
                        right -= a * comb(d - 1, j) * b0 ** (j + 1) / s**d
                check(left - right)
                cases += 1
    return cases


def first_two():
    def pf(f, var):
        out = set()
        for g in h.cancel(f).as_numer_denom():
            for item, _ in h.factor_list(g)[1]:
                if item.has(var):
                    out.add(h.Poly(item, var).monic().as_expr())
        return out

    T = z - 1
    N = (U - u) * (U + w) + (1 - u * w) * T
    count = []
    for align in [True, False]:
        var, b0 = (w, u) if align else (u, -w)
        letters = [
            U,
            U - b0,
            U - z * b0,
            1 + U * b0,
            U**2 + z,
            (U - b0) ** 2 + T * (1 + b0 * b0),
        ]
        if not align:
            letters += [z + U * b0]
        admissible = set().union(*(pf(f, U) for f in letters))
        for high in ([False, True, None] if align else [False, True]):
            values = [0, 1 / U] if align else [U / z, U]
            if high:
                values = [1 / U, 1 / u] if align else [U / z, 1 / w]
            divisors = [u + w, U - u, N if high else U + z * w]
            if high is None:
                values = [0, 1 / u]
                divisors = [u + w, U + w]
            if not align:
                divisors.append(U + w)
            for g in divisors:
                if g.has(var):
                    P = h.Poly(g, var)
                    assert P.degree() == 1
                    assert pf(P.LC(), U) <= admissible
                    values.append(-P.TC() / P.LC())
                else:
                    assert pf(g, U) <= admissible
            for i, j in combinations(values, 2):
                assert pf(i - j, U) <= admissible, (i, j)
            count.append(len(list(combinations(values, 2))))
    return count


def conic():
    # Full list of exceptional positions.
    D = (z + A * A) * (1 + q * q) - c * c * (1 + A * q) ** 2
    E = z - c * c + s2 * A**2
    T = z - 1
    Q = (A - q) ** 2 + T * (1 + q * q)
    f0, f1, f2, f3, f4, f5, f6 = radicals(q * q, z, c)
    check(h.Poly(D, A).LC() - f5, h.discriminant(D, A) + 4 * f0 * f3)
    for root, value in [
        (0, f4),
        (-1 / q, f0 * f1 / q**2),
        (q, f0 * f2),
        (z * q, f1 * f3),
        (-z / q, f6 / q**2),
    ]:
        check(D.subs(A, root) - value)
    check(
        D + c * c * (1 + A * q) ** 2 - (z + A * A) * (1 + q * q),
        D - c * c * (A - q) ** 2 - E * (1 + q * q),
        D - s2 * (1 + A * q) ** 2 - Q,
    )
    # Secant inverse. Check identity with both sheets at a nonreal point.
    L, P = h.symbols("L P")
    a0 = h.I * L
    y0 = h.I * c * (1 + a0 * q)
    Z = D.subs(z, L**2)
    offset = (Z.diff(A).subs(A, a0) - 2 * P * y0) / (P**2 - f5)
    check(Z.subs(A, a0) - y0**2, (y0 + offset * P) ** 2 - Z.subs(A, a0 + offset))
    return 7


def radicals(x, z, c):
    s = 1 - c * c
    return [
        1 + x,
        1 + z * x,
        z - c * c + s * x,
        z - c * c + s * z * x,
        z - c * c + z * x,
        1 + s * x,
        z * (1 + x) * (z + x) - c * c * (z - 1) ** 2 * x,
    ]


def reductions():
    t = fmpq_poly([0, 1])
    rows = total = 0
    max_block = 0
    for value in (2, 3, 5):
        L = fmpq(value)
        z = L * L
        c = fmpq(3, 5)
        factors = radicals(t * t, z, c)
        df = [
            0,
            t * t,
            1,
            1 + (1 - c * c) * t * t,
            1 + t * t,
            0,
            (1 + t * t) * (2 * z + t * t) - 2 * c * c * (z - 1) * t * t,
        ]
        for bits in range(1, 128):
            f = fmpq_poly([1])
            d = fmpq_poly([])
            for i in range(len(factors)):
                if bits >> i & 1:
                    d = d * factors[i] + f * df[i]
                    f = f * factors[i]
            n = f.degree()
            max_block = max(max_block, n // 2)
            assert n % 2 == 0 and n <= 16
            deriv = f.derivative()
            gcd, inv, _ = deriv.xgcd(f)
            assert gcd == 1
            trace = fmpq(0)
            for j in range(n - 1):
                P = t**j
                g = (P * d * inv) % f
                m, res = divmod(g * deriv - P * d, 2 * f)
                assert not res
                m -= g.derivative()
                assert m.degree() <= n - 2
                assert all(not m[i] for i in range(1 - j % 2, n, 2))
                trace += m[j]
                check_eq = 2 * f * (m + g.derivative()) + P * d - g * deriv
                assert not check_eq
                rows += 1
            assert 2 * f[n] * trace + (n - 1) * d[n] == 0
            total += 1
    return {
        "matrices": total,
        "derivative_rows": rows,
        "largest_parity_block": max_block,
        "max_genus": max_block // 2,
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "raw_moments": gaussian(),
                "gaussian_faces": face(),
                "rational_pairs": first_two(),
                "radicals": conic(),
                "periods": reductions(),
            },
            sort_keys=True,
            indent=2,
        )
    )
