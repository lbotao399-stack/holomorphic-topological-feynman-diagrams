"""Square classes and positive twelve-length check for all sums on core 64."""

import json
from itertools import product
import sympy as S

a, b, s, A, B, C = S.symbols("a b s A B C", positive=True)


def degree(q):
    """Square-free representative in a, with algebraic constants in the other arms."""
    if q == 0:
        return None
    n, d = S.cancel(q).as_numer_denom()
    return sum(S.degree(f, a) for f, e in S.factor_list(n * d)[1] if e % 2)


def angular():
    U = B - s
    left = [A * a * s, s + a]
    right = [C * b * U, b, U + b, C + b]
    angles = [
        (A * (s + a) / (s * a), left[1], left[0]),
        (C * (U + b) / (U * b), right[2], right[0]),
        (U * (C + b) / (C * b), right[3], right[0]),
    ]
    sites = [0, -a, -A * a / (A + a), B, B + b, B + C * b / (C + b)]
    # Check the divisor list and the root quotient for every total differential.
    count = 0
    for q, P, Q in angles:
        num, den = S.cancel(q).as_numer_denom()
        for f in (num, den, num + den):
            assert S.degree(f, s) <= 1
            if f.has(s):
                assert any(S.cancel(f.subs(s, t)) == 0 for t in sites)
        for r in (s, a, b, A, B, C):
            w = S.cancel(q.diff(r) / (2 * q * (1 + q)))
            multiplier = S.factor(q * Q / P)
            n, d = multiplier.as_numer_denom()
            assert all(e % 2 == 0 for f, e in S.factor_list(n * d)[1])
            assert S.cancel(q * w**2 - multiplier * P / Q * w**2) == 0
            count += 1
    rows = []
    for i, j in product(range(2), range(4)):
        P = left[i] * right[j]
        assert S.degree(P, s) <= 2
        vals = [P.subs(s, t) for t in sites] + [S.Poly(P, s).LC()]
        powers = [degree(z) for z in vals]
        assert all(d in [None, 0, 1] for d in powers)
        rows.append(powers)
    return dict(
        derivatives=count, s_poles=list(map(str, sites)) + ["infinity"], exterior=rows
    )


def boundary():
    # Classes before the final moving lower limit on the first triangle.
    x, y, k = S.symbols("x y k", positive=True)
    h = x + y
    classes = [1, y, y + 1, y - 1, x + y, x + 1, x * y]
    args = [
        (x**2 / (h * (x + 1)), h, x + 1),
        (y**2 / (h * (y + 1)), h, y + 1),
        (x * y / h, x * y, h),
        (x / (y * (x + 1)), x * y, x + 1),
        (x * (y + 1) / y, x * y, y + 1),
        (1 / ((x + 1) * (y + 1)), y + 1, x + 1),
    ]
    # atan versus atanh changes rational factors only.
    for q, P, Q in args:
        n, d = S.cancel(q * Q / P).as_numer_denom()
        assert all(e % 2 == 0 for f, e in S.factor_list(n * d)[1])
    poles = [y, 0, y - 1, y * y / (y + 1), 2 * y, 1, 1 - y, 0, 1 / (y + 1), y + 1]
    for p in poles:
        assert p == 0 or S.degree(S.factor(S.together(p).as_numer_denom()[0]), y) <= 2
    powers = [degree(S.sympify(z).subs(y, a + k)) for z in classes + poles]
    assert all(d in [None, 0, 1] for d in powers)
    return dict(angles=len(args), lower=powers)


def control():
    # Inner six on the normalized triangle, without an extra root.
    half = S.Rational(1, 2)

    def beta(x, y):
        return S.gamma(x) * S.gamma(y) / S.gamma(x + y)

    inner = S.Rational(4, 15) * beta(half, 3 * half) * 3 * beta(2, 2)
    assert inner == S.pi / 15
    i, k = S.symbols("i k", positive=True)
    M = i * k + i + k
    p = 1 + k
    q = 1 + i
    positions = (
        S.Rational(4, 35)
        * (M / k) ** (7 * half)
        * (M / i) ** (5 * half)
        * M**6
        * S.gamma(7 * half)
        * S.gamma(5 * half)
        / S.gamma(7)
    )
    pref = S.simplify(
        (i * k) ** (11 * half) / M**12 * positions * inner * beta(half, 3 * half)
    )
    assert S.simplify(pref - S.pi**3 * i**3 * k**2 / 134400) == 0
    # u=1/(b+p), v^2=1-pu
    u, v = S.symbols("u v", positive=True)
    f = b**3 / (b + p) ** 4 / (q * (b + p) - 1) ** 3
    h = (1 - p * u) ** 3 / (q - u) ** 3
    assert S.cancel(f.subs(b, 1 / u - p) / u**4 - h) == 0
    assert (
        S.cancel(
            h.subs(u, (1 - v**2) / p) * 4 * v**2 / p**2 - 4 * p * v**8 / (M + v**2) ** 3
        )
        == 0
    )
    X = S.sqrt(M + v**2)
    F = v * X + 2 * M * v / X - 3 * M * S.asinh(v / S.sqrt(M))
    assert S.simplify(F.diff(v) - 2 * v**4 / X**3) == 0
    ans = S.simplify(pref * S.sqrt(p) * F.subs(v, 1))
    exact = S.simplify(ans.subs({i: 1, k: 1}).rewrite(S.log))
    assert (
        S.simplify(
            S.expand_log(exact, force=True)
            - S.sqrt(2) * S.pi**3 * (5 - S.Rational(9, 2) * S.log(3)) / 134400
        )
        == 0
    )
    return dict(
        bare=str(inner), outer=str(pref), unit="sqrt(2)*pi^3*(5-9*log(3)/2)/134400"
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(roots=angular(), inner=boundary(), check=control()),
            indent=2,
            default=int,
        )
    )
