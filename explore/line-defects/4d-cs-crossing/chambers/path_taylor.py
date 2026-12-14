"""Check the quadrant recurrences and the angular boundary alphabets."""

from collections import Counter
from itertools import combinations, permutations, product
from functools import cache
import json
import sympy as sp
from path_jets import x, y, z, s, v, t, d, e, G, Q, W, X, Y, Z, S, T, a, b, check


@cache
def valuations(poly):
    coeff = sp.Poly(poly, x, y, z, s, v, t)
    assert min(coeff.coeffs()) > 0
    support = coeff.monoms()
    return tuple(
        min(sum(i * j for i, j in zip(I, m)) for m in support)
        for I in product((0, 1), repeat=6)
    )[1:-1]


def profile(factors):
    vals = [2 * sum(I) for I in product((0, 1), repeat=6)][1:-1]
    for poly, deg in factors:
        vals = [r + deg * n for r, n in zip(vals, valuations(poly), strict=True)]
    assert min(vals) > 0
    return dict(sorted(Counter(vals).items()))


def paths():
    R = Q * (t + z + x) - x * x
    b1 = v * (t + z + x) + t * x
    norms = v * b1 + x * a
    F = y * (y * Y + s * b1) * (y * Y + z * a)
    rows = []
    for p, q, h, i, j, k, l in [
        (R, Z, b, -b1, -a, -v, -x),
        (R, T, z * Q + x * y, -b1, a - b1, -(v + x), x),
        (T, Z, s * Q + v * y, b1 - a, -a, v, -(v + x)),
    ]:
        check(
            p * q - h * h - G * Q,
            p * k + h * l - Q * i,
            h * k + q * l - Q * j,
            k * i + l * j - norms,
        )
        rows.append(
            [
                profile([(y * t * s * z, 2), (G, -4), (Y, -2), (p, -1), (q, -1)]),
                profile(
                    [(F, 2), (G, -6), (Y, -4), (norms, 2), (Q, -2), (p, -1), (q, -1)]
                ),
            ]
        )
    boundary = [
        profile([(y * t * s * z * k, 2), (G, -4), (Q, -2), (Y, -3), (r, -1)])
        for k, r in [(v, Z), (v + x, T)]
    ]
    # Determinant identity for unsplit resistances.
    M = sp.diag(1 / t, 1 / s + 1 / d, 1 / z + 1 / e) + sp.Matrix(
        [[1 / v + 1 / x, -1 / v, -1 / x], [-1 / v, 1 / v, 0], [-1 / x, 0, 1 / x]]
    )
    D = M.det() * t * s * z * d * e * v * x
    check(D * Y - t * s * z * G.subs(y, d + e) - (d * Y + s * b1) * (e * Y + z * a))
    return {"doubled_depths_angular": rows, "doubled_depths_boundary": boundary}


def mixed():
    aa, bb, cc, dd, kk, hh = [1 / f for f in [x, y, t, s, v, z]]
    pi = x * y * t * s * v * z
    M = sp.Matrix([[aa + cc + kk, -kk], [-kk, bb + dd + kk]])
    P = sp.Matrix([[aa, 0, 0], [0, bb, 0]])
    R = sp.Matrix([[cc, 0, 0], [0, dd, 0]])
    D = M.det()
    J = M.adjugate()
    L = sp.Matrix([z * (Z - a), z * a, G - z * Z]) / pi
    U = sp.Matrix([z * (Z - b), z * b, G - z * Z]) / pi
    A = (
        (G / pi * (D * sp.diag(aa, bb, hh) - P.T * J * P) - L * L.T) * pi / D
    ).applyfunc(sp.cancel)
    B = (
        (G / pi * (D * sp.diag(cc, dd, hh) - R.T * J * R) - U * U.T) * pi / D
    ).applyfunc(sp.cancel)
    P0 = sp.diag(0, 0, hh)
    F = ((-G / pi * (P.T * J * R + D * P0) + L * U.T) * pi / D).applyfunc(sp.cancel)
    check(
        *(A.diagonal() - sp.Matrix([[X, Y, Z]])),
        *(B.diagonal() - sp.Matrix([[T, S, Z]]))
    )
    check(
        *(
            F[:2, :2]
            - sp.Matrix(
                [
                    [-s * v - s * y - v * y - v * z, -t * y + v * z],
                    [-s * x + v * z, -t * v - t * x - v * x - v * z],
                ]
            )
        )
    )
    for m in (A, B, F, F.T):
        check(*(m * sp.ones(3, 1)))
    delta = sp.Matrix([[-1, 1, 0]])
    n = 0
    for matrix, total in [(A, W), (B, Q)]:
        for i, j in permutations(range(3), 2):
            R = sp.eye(3)[:, [i, j]] * sp.diag(-1, 1)
            N = R.T * matrix * R
            check(
                N.det() - G * total, (delta * R * N.adjugate() * R.T * delta.T)[0] - Z
            )
            n += 1
    return {"quadratic_blocks": 3, "principal_minor_norms": n}


def factors(expressions):
    return {
        str(f)
        for expr in expressions
        for part in sp.together(expr).as_numer_denom()
        for f, _ in sp.factor_list(part)[1]
    }


def differences(letters):
    return [i - j for i, j in combinations(letters, 2)]


def adjacent():
    p, q, r, A, B = sp.symbols("p q r A B")
    k = r - p * q
    D = 1 - r * r + p * p + q * q + 2 * r * p * q
    corners = [
        ((p + r * q) / D, (q + r * p) / D),
        (1 / (p + r * q), r / (p + r * q)),
        (r / (q + r * p), 1 / (q + r * p)),
    ]
    lo = (p + k * B) / (1 + p * p)
    left = ((1 + q * q) * B - q) / k
    right = (1 - q * B) / p
    for (a0, b0), f, g in zip(corners, [lo, left, right], [left, right, lo]):
        check(f.subs(B, b0) - a0, g.subs(B, b0) - a0)
    jac = (
        sp.Matrix([A * A, B * B, p * A, q * B, A * B * k])
        .jacobian([A, B, p, q, r])
        .det()
    )
    check(jac - 4 * A**3 * B**3)
    b1, b2, b3 = [b for _, b in corners]
    fac = set()
    for letters in [
        [0, -p / k, b1, b3],
        [0, q / (1 + q * q), b1, b2],
        [0, 1 / q, b2, b3],
    ]:
        fac.update(factors(differences(letters)))
    assert fac <= factors(
        [p, q, r, 1 - r, 1 + r, k, p + r * q, q + r * p, D, 1 + p * p, 1 + q * q]
    )
    for sign in (-1, 1):
        check(D.subs(p, sign * sp.I) - (q + sign * sp.I * r) ** 2)
    return {"B_difference_factors": sorted(fac)}


def opposite():
    P, B, g, u = sp.symbols("P B g u")
    rows = []
    for new, old, extra in [
        (1 / (g * B), 1 / g, [1 / g, P / g]),
        (g / B, g, [g, P * g]),
        (g * B, g, [1 / g, 1 / (P * g)]),
        (B / g, 1 / g, [g, g / P]),
    ]:
        esq = [-1, -1 / P**2, -(old**2), -(new**2)]
        raw = differences(esq)
        bletters = [0, 1, -1] + [s * f for s in (-1, 1) for f in extra + [1 / (P * g)]]
        assert factors(raw) <= factors(
            differences(bletters) + [P, g, B] + [B - f for f in bletters]
        )
        diffs = differences(bletters) + raw
        polys = {
            f
            for expr in diffs
            for part in sp.together(expr).as_numer_denom()
            for f, _ in sp.factor_list(part)[1]
            if not f.has(B)
        }
        gletters = {0, 1, -1}
        ufacs = set()
        for f in polys:
            for term, _ in sp.factor_list(f.subs(P, u**2), extension=sp.I)[1]:
                assert sp.degree(term, g) <= 1
                if not term.has(g):
                    ufacs.add(term)
                    continue
                gletters.add(sp.cancel(-term.subs(g, 0) / term.diff(g)))
                ufacs.add(term.diff(g))
        assert gletters <= {
            0,
            1,
            -1,
            sp.I,
            -sp.I,
            u**2,
            -(u**2),
            1 / u**2,
            -1 / u**2,
            sp.I / u**2,
            -sp.I / u**2,
            1 / u,
            -1 / u,
            sp.I / u,
            -sp.I / u,
        }
        final = {
            f.monic()
            for expr in differences(gletters) + list(ufacs)
            for part in sp.together(expr).as_numer_denom()
            for f, _ in sp.Poly(part, u, extension=sp.I).factor_list()[1]
        }
        root = sp.Poly(u * (u**24 - 1), u, extension=sp.I)
        assert all(root.rem(f).is_zero for f in final)
        rows.append(
            {
                "g_letters": sorted(map(str, gletters)),
                "last_factors": sorted(str(f.as_expr()) for f in final),
            }
        )
    return rows


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "paths": paths(),
                "mixed": mixed(),
                "adjacent": adjacent(),
                "opposite": opposite(),
            },
            sort_keys=True,
            indent=2,
        )
    )
