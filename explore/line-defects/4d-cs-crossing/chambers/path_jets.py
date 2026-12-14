"""Algebraic checks for signed K4 periods and their two integration charts."""

from itertools import combinations, product
from math import comb, factorial
from fractions import Fraction as F
from functools import lru_cache
import json

import sympy as h

x, y, z, s, v, t, d, e = h.symbols("x y z s v t d e")
Q = x + y + v
W = s + t + v
G = h.Matrix([[Q, -v, -x], [-v, W, -t], [-x, -t, t + x + z]]).det()
X, Y, Z, S, T = [G.diff(k) for k in (x, y, z, s, t)]
a = x * W + t * v
b = t * Q + v * x


def check(*zeros):
    for f in zeros:
        assert h.cancel(f) == 0, f


def shares(A, B, V, product_resistances, direct=0):
    A, B = h.diag(*A), h.diag(*B)
    M = A + B
    for i, j, k in V:
        M[i, i] += 1 / k
        M[j, j] += 1 / k
        M[i, j] -= 1 / k
        M[j, i] -= 1 / k
    J = M.adjugate() * product_resistances
    ones = h.ones(len(A.diagonal()), 1)
    left = list(A * J * B * ones)
    right = list(B * J * A * ones)
    if direct:
        left.append(product_resistances * M.det() / direct)
        right.append(left[-1])
    check(sum(left) - sum(right))
    return list(map(h.cancel, left + right))


def geometry():
    check(
        Y - W * (x + t + z) + t * t,
        Z - Q * W + v * v,
        T - Q * (x + v + s + z) + (x + v) ** 2,
        Y * Z - a**2 - G * W,
        S * Z - b * b - G * Q,
    )
    b1 = v * (t + z + x) + t * x
    check(G - y * Y - s * b1 - z * a)
    path = shares(
        [1 / t, 1 / s, 1 / z],
        [0, 1 / d, 1 / e],
        [(0, 1, v), (0, 2, x)],
        t * s * z * d * e * v * x,
    )
    expected = [
        e * s * x + d * v * z + s * (v * z + x * z + y * z),
        e * b1 + z * b,
        d * a + s * b,
        0,
        e * Y + z * a,
        d * Y + s * b1,
    ]
    check(
        *[
            actual - want.subs(y, d + e)
            for actual, want in zip(path, map(h.sympify, expected))
        ]
    )
    check(sum(path[:3]) - G.subs(y, d + e))
    assert all(min(h.Poly(p, x, s, z, d, e, v, t).coeffs()) >= 0 for p in path)
    C = G - z * Z
    mixed = shares(
        [1 / x, 1 / y], [1 / t, 1 / s], [(0, 1, v)], x * y * s * t * v * z, z
    )
    check(
        *[i - j for i, j in zip(mixed, [z * (Z - a), z * a, C, z * (Z - b), z * b, C])]
    )
    check(sum(mixed[:3]) - G)
    for swap, src, dst in [
        ({x: v, v: x, s: z, z: s}, [G, Q, Y, Z], [G, Q, Y, Q * (t + z + x) - x * x]),
        ({x: t, t: x, y: s, s: y}, [G, Q, Y, Z, a], [G, W, S, Z, b]),
        (
            {x: y, y: x, t: s, s: t},
            [G, Q, Y, S, Z, a, b],
            [G, Q, X, T, Z, Z - a, Z - b],
        ),
        ({x: v, v: x, s: z, z: s}, [G, Q, Y, S], [G, Q, Y, Z]),
    ]:
        check(*[l.xreplace(swap) - r for l, r in zip(src, dst)])
    check(Y.diff(z) - W, X.diff(z) - W, S.diff(z) - Q, T.diff(z) - Q)
    return {
        "path_terms": [
            len(h.Poly(i, x, s, z, d, e, v, t).terms()) for i in path if i != 0
        ],
        "mixed_terms": [len(h.Poly(i, x, y, z, s, v, t).terms()) for i in mixed],
        "projective_permutations": 4,
    }


def opposite():
    A, w, r, u, P, E, R, B, sg, alpha, g = h.symbols("A w r u P E R B sigma alpha g")
    orig = {
        x: w * (1 - u),
        v: w * u,
        y: 1 - w,
        s: A * r - w * u,
        z: A * (1 - r) - w * (1 - u),
    }
    check(
        Q.subs(orig) - 1,
        T.subs(orig) - A + w * w,
        Y.subs(orig) - A * (t + A * r * (1 - r)),
        G.subs(orig) - Y.subs(orig) * (1 - w * w / A) + A * w * w * (u - r) ** 2,
    )
    det = h.Matrix([orig[j] for j in (x, v, s, z)]).jacobian([w, u, A, r]).det()
    check(det * det - (A * w) ** 2)
    C = 1 / (1 + E**2 * P**2)
    WW = P**2 * (1 + E**2) * C
    al = E**2 / (1 + E**2)
    AA = WW / al
    rr = R**2 / (1 + R**2)
    uu = rr + R * sg / (E * (1 + R**2))
    tt = AA * rr * (1 - rr) * (1 / B**2 - 1)
    check(
        h.Matrix([al, WW]).jacobian([E, P]).det() - 4 * E * P * C**2 / (1 + E**2),
        1 - WW * al - C,
        WW * (1 - al) - P**2 * C,
        (AA - WW**2) - (P * (1 + E**2) * C / E) ** 2,
        AA * (tt + AA * rr * (1 - rr)) - (AA * R / ((1 + R**2) * B)) ** 2,
        WW**2 * (uu - rr) ** 2 - AA * rr * (1 - rr) * C * P**2 * sg**2,
        uu.subs(sg, -E * R),
        uu.subs(sg, E / R) - 1,
        rr - al * uu.subs(sg, R / E),
        1 - rr - al * (1 - uu.subs(sg, -1 / (R * E))),
    )
    factors = set()
    for Rg in (E * g, E / g, g / E, 1 / (E * g)):
        for f in (rr, uu, tt, WW, AA):
            folded = f.subs(R, Rg)
            check(folded - folded.subs(E, -E))
        # Square-root and Jacobian numerators and denominators.
        for f in (
            R,
            Rg,
            E,
            P,
            B,
            1 + E**2,
            1 + R**2,
            1 + E**2 * P**2,
            1 - P**2 * sg**2 * B**2,
        ):
            n, d = h.together(f.subs(R, Rg)).as_numer_denom()
            factors.update(str(term) for q in (n, d) for term, _ in h.factor_list(q)[1])
    gletters = [0, 1, -1, P, -P, 1 / P, -1 / P]
    end = alphabet(gletters, P)
    assert end == ["P", "P + 1", "P + I", "P - 1", "P - I"]
    return {"rational_factors": sorted(factors), "terminal_factors": end}


def alphabet(letters, variable):
    return sorted(
        {
            str(f.monic().as_expr())
            for i, j in combinations(letters, 2)
            if i != j
            for n in h.together(i - j).as_numer_denom()
            for f, _ in h.Poly(n, variable, extension=h.I).factor_list()[1]
        }
    )


def adjacent():
    p, q, r, w, u = h.symbols("p q r w u")
    D = 1 - r**2 + p**2 + q**2 + 2 * r * p * q
    A = (p + r * q) / D
    B = (q + r * p) / D
    xx = A * B * (r - p * q)
    tv = p * A
    vv = q * B
    check(
        xx + tv * (1 - tv) - A**2,
        xx + vv * (1 - vv) - B**2,
        xx + tv * vv - r * A * B,
        1 - tv - vv - (1 - r**2) / D,
    )
    # Clear denominators by row before taking the determinant.
    rows = []
    for f, deg in [(xx, 2), (tv, 1), (vv, 1)]:
        top = h.cancel(f * D**deg)
        rows.append([D * top.diff(a) - deg * top * D.diff(a) for a in (p, q, r)])
    check(h.Matrix(rows).det() - 4 * (p + r * q) ** 2 * (q + r * p) ** 2 * D**2)
    check(
        D.subs(p, -r * q) - (1 - r**2) * (1 + q**2),
        D.subs(p, -q / r) - (1 - r**2) * (1 + q**2 / r**2),
        D.subs(p, r / q) - (1 + q**2) * (1 + r**2 / q**2),
    )
    I = h.I
    rr = 2 * w / (1 + w * w)
    qq = 2 * u / (1 - u * u)
    rc = (1 - w * w) / (1 + w * w)
    qc = (1 + u * u) / (1 - u * u)
    check(rc**2 + rr**2 - 1, qc**2 - qq**2 - 1)
    check(D.subs({p: -rr * qq + I * rc * qc, q: qq, r: rr}))
    allowed = [0, 1, -1, I, -I] + [
        sign * I * factor
        for factor in [w, 1 / w, (1 - w) / (1 + w), (1 + w) / (1 - w)]
        for sign in (-1, 1)
    ]
    roots = [
        h.cancel(f)
        for f in (
            -rr * qq,
            -qq / rr,
            -rr * qq + I * rc * qc,
            -rr * qq - I * rc * qc,
            0,
            rr / qq,
        )
    ]
    for fac in [
        D.subs({p: 0, q: qq, r: rr}),
        qq,
        qq - I,
        qq + I,
        qq - I * rr,
        qq + I * rr,
    ] + [i - j for i, j in combinations(roots, 2)]:
        for part in h.together(fac).as_numer_denom():
            for f, _ in h.factor_list(h.expand(part), extension=I)[1]:
                if f.has(u):
                    poly = h.Poly(f, u)
                    assert poly.degree() == 1
                    assert any(h.cancel(poly.eval(root)) == 0 for root in allowed), f
                else:
                    assert all(
                        str(b.monic().as_expr())
                        in ["w", "w + 1", "w - 1", "w + I", "w - I"]
                        for b, _ in h.Poly(f, w, extension=I).factor_list()[1]
                    )
    factors = alphabet(allowed, w)
    assert len(factors) == 7
    # Clear the eighth-power Cayley denominator, allowing the pole and zero.
    polynomial = h.Poly(
        ((1 + I * w) ** 8 - (1 - I * w) ** 8) * (1 + w * w), w, extension=I
    )
    for f in factors:
        assert polynomial.rem(h.Poly(h.sympify(f), w, extension=I)).is_zero
    return {"u_letters": len(allowed), "terminal_factors": factors}


def mixed_moments(maximum=6):
    """Sum of all nine placements with fixed order, before direct factors."""
    from pair import right

    u, w, p, r = h.symbols("u w p r")
    A = (1 - p) * u + p * w
    B = r * u + (1 - r) * w
    # Here p=(W-1)/Z, r=(Q-1)/Z, since 1/Q=p/(1-r).
    X = (1 - r) / p
    Y = (1 - p) / r
    ZZ = X * Y - 1
    check(
        (Y - 1) - p * ZZ,
        (X - 1) - r * ZZ,
        ((X - 1) * u * Y + (Y - 1) * w) - A * ZZ,
        ((Y - 1) * w * X + (X - 1) * u) - B * ZZ,
    )
    check(
        (X - 1) * (Y - 1) / (X * Y * ZZ**2) * h.Matrix([X, Y]).jacobian([p, r]).det()
        - (1 - p - r) / ((1 - p) * (1 - r))
    )

    def triangle(i, j):
        return F(factorial(i) * factorial(j), factorial(i + j + 2))

    def harmonic(i):
        return sum(F(1, (k + 1) ** 2) for k in range(i + 1))

    @lru_cache(None)
    def rational(i, j):
        val = (
            triangle(i, j)
            + harmonic(i)
            + harmonic(j)
            - sum(triangle(k, l) for k in range(i + 1) for l in range(j + 1))
        )
        check(right(i, j) - val + h.pi**2 / 6)
        return val

    @lru_cache(None)
    def powers(a, b):
        # Coefficient pair in 1,zeta(2) for A^a B^b, integrating the two
        # independent unit variables before the remaining triangle.
        out = F(0)
        for i in range(a + 1):
            for j in range(b + 1):
                factor = F(comb(a, i) * comb(b, j), (1 + a - i + j) * (1 + i + b - j))
                out += factor * sum(
                    (-1) ** (k + l)
                    * comb(a - i, k)
                    * comb(b - j, l)
                    * rational(i + k, j + l)
                    for k in range(a - i + 1)
                    for l in range(b - j + 1)
                )
        return out, -F(1, (1 + a) * (1 + b))

    def jets(i, j, k, l):
        terms = [
            (((-1) ** (p + q)) * comb(i, p) * comb(k, q), powers(j + p, l + q))
            for p in range(i + 1)
            for q in range(k + 1)
        ]
        row = tuple(sum(v * entry[a] for v, entry in terms) for a in range(2))
        assert row[1] == -F(
            factorial(i) * factorial(j) * factorial(k) * factorial(l),
            factorial(i + j + 1) * factorial(k + l + 1),
        )
        return row

    allrows = {
        t: jets(*t) for t in product(range(maximum + 1), repeat=4) if sum(t) <= maximum
    }
    for t, row in allrows.items():
        assert allrows[t[2:] + t[:2]] == allrows[t[1::-1] + t[:1:-1]] == row
    # Arbitrary direct derivative order d contributes d! to the eventual product.
    U, H = h.symbols("U H")
    for j in range(maximum + 1):
        for d in range(maximum + 1 - j):
            primitive = sum(
                (-1) ** i
                * comb(d, i)
                * H**i
                * (z / (U + z * H)) ** (3 + j + i)
                / (3 + j + i)
                for i in range(d + 1)
            )
            check(
                primitive.diff(z)
                - z ** (2 + j) * U ** (1 + d) / (U + z * H) ** (4 + j + d)
            )
    return {
        "triangle_terms": rational.cache_info().currsize,
        "jet_tuples": len(allrows),
        "examples_constant_zeta2": {
            "".join(map(str, t)): list(map(str, allrows[t]))
            for t in [
                (0, 0, 0, 0),
                (1, 0, 1, 0),
                (1, 0, 0, 1),
                (2, 0, 2, 0),
                (1, 2, 1, 2),
            ]
        },
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "network": geometry(),
                "opposite": opposite(),
                "adjacent": adjacent(),
                "mixed": mixed_moments(),
            },
            indent=2,
            sort_keys=True,
        )
    )
