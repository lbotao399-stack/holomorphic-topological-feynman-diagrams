"""Exact rational channels and successive word alphabets for Wilson graph 3."""

from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from pathlib import Path
import json, runpy, sys
import sympy as s

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import resistance

opposite = runpy.run_path(str(HERE.parent / "square-opposite" / "check.py"))
series = opposite["series"]
simple = opposite["simple"]


def graph():
    key, X, H, Y, channels, rows = list(resistance.cores())[3]
    assert key == ((0, 2), (0, 3), (1, 4), (1, 5), (2, 3), (2, 4), (3, 5), (4, 5))
    U, V, c, d, j, W, Z, unused = X.context().gens()
    M = Z * W + j * (Z + W)
    R = U * V + j * (U + V)
    T = Z + W + Z * W
    A = U * V + j * (T - U * V)
    den = M * U * V * j * (1 - j)
    images = [
        R * U * j * (1 - j),
        R * V * j * (1 - j),
        c * den,
        d * den,
        R * U * V * (1 - j),
        (W - U) * U * V * j * (1 - j),
        (Z - V) * U * V * j * (1 - j),
        M * U * V * j,
    ]
    assert X.compose(*images) == A * U * V
    assert H.compose(*images) == R**2 * T * U * V * j * (1 - j)
    assert Y.compose(*images) == R**2 * M**2 * (U * V * j * (1 - j)) ** 3 * (
        1 + (1 + Z) * c + (1 + W) * d + T * c * d
    )
    out = {}
    for (p, q), (exponent, n, gcd) in zip(channels, [(9, 3365, 192), (7, 535, 384)]):
        assert q == exponent and p.content() == gcd and len(p) == n
        m = (q - 3) // 2
        assert p.compose(V, U, d, c, j, Z, W, unused) == p
        terms = sorted((tuple(map(int, a)), int(b)) for a, b in p.terms())
        assert all(
            sum(a) == 4 * m and max(a[:4]) <= m and max(a[4:]) <= m + 1
            for a, b in terms
        )
        out[q] = terms
    return out


def jacobians():
    u, v, w = s.symbols("u v w")
    D = u * v + v * w + w * u
    a, b, e = D / v, D / u, D / w
    assert all(
        s.cancel(x - y) == 0
        for x, y in zip(
            (a * e / (a + b + e), b * e / (a + b + e), a * b / (a + b + e)), (u, v, w)
        )
    )
    assert (
        s.cancel(
            s.Matrix([a, b, e]).jacobian([u, v, w]).det() + D**3 / (u * v * w) ** 2
        )
        == 0
    )
    assert (
        s.cancel(s.Matrix([u / D, v / D, w / D]).jacobian([u, v, w]).det() + 1 / D**3)
        == 0
    )


@cache
def radial(i, l, q, D, k):
    """Coefficients of one and arctan(1/D) after integrating c,d."""
    m = (q - 3) // 2
    beta = Q(
        prod(range(1, l + 1)) * 2 ** (l + 1), prod(q - 2 * j for j in range(1, l + 2))
    )
    out = [0, 0]
    for r in range(i + 1):
        b = r + l - m
        for tag, n, coef in simple(b, l + 1):
            pref = coef * comb(i, r) * (-1) ** (i - r) * D ** (-2 * b - 1)
            if tag:
                x, y = 0, Q(1)
                for t in range(2, n + 1):
                    x = ((2 * t - 3) * x - D / (1 + D**2) ** (t - 1)) / (2 * t - 2)
                    y *= Q(2 * t - 3, 2 * t - 2)
            else:
                x, y = D ** (1 - 2 * n) / (2 * n - 1), 0
            out[0] += pref * x
            out[1] += pref * y
    return tuple(2 * beta * k ** (l - i) * t for t in out)


def radial_check():
    z, D = s.symbols("z D")
    count = 0
    for m in [2, 3]:
        for l in range(m + 1):
            for b in range(l - m, l + 1):
                pieces = list(simple(b, l + 1))
                assert (
                    s.cancel(
                        z**b / (1 + z) ** (l + 1)
                        - sum(c / (z + t) ** n for t, n, c in pieces)
                    )
                    == 0
                )
                T = 0
                for tag, n, coef in pieces:
                    if tag:
                        t = s.atan(1 / D)
                        for h in range(2, n + 1):
                            t = ((2 * h - 3) * t - D / (1 + D**2) ** (h - 1)) / (
                                2 * h - 2
                            )
                    else:
                        t = D ** (1 - 2 * n) / (2 * n - 1)
                    T += coef * t
                assert (
                    s.cancel(s.diff(T, D) + D ** (2 * b) / (1 + D**2) ** (l + 1)) == 0
                )
                count += 1
    return count


@cache
def integrate_j(r, h, sr, sm, U, V, Z, W):
    """Ordinary partial fraction integration and exact interpolation check."""
    N = U * V
    T = Z + W + Z * W
    factors = [
        (N, T - N, -1),
        (N, U + V, sr),
        (Z * W, Z + W, sm),
        (Q(0), Q(1), r),
        (Q(1), Q(-1), h),
    ]
    degree = sum(p for _, _, p in factors)
    out = [Q(0)] * 4
    pol = []
    poles = []
    if degree >= 0:
        pol = series([(a, b, p) for b, a, p in factors], degree)[::-1]
        out[0] = sum(c / (j + 1) for j, c in enumerate(pol))
    for i, (b, a, p) in enumerate(factors):
        if p >= 0:
            continue
        x = -b / a
        assert x < 0
        local = series(
            [(c + d * x, d, n) for j, (c, d, n) in enumerate(factors) if j != i], -p - 1
        )
        for j, coeff in enumerate(local):
            coeff *= a**p
            n = -p - j
            poles.append((x, n, coeff))
            if n == 1:
                out[i + 1] += coeff
            else:
                out[0] += coeff * ((1 - x) ** (1 - n) - (-x) ** (1 - n)) / (1 - n)
    # After clearing the common denominator the degree is at most the
    # larger of numerator degree and denominator degree.
    lim = max(
        sum(max(0, p) for _, _, p in factors), sum(max(0, -p) for _, _, p in factors)
    )
    for t in range(lim + 1):
        value = sum(c * t**i for i, c in enumerate(pol)) + sum(
            c / (t - x) ** n for x, n, c in poles
        )
        assert value == prod((a * t + b) ** p for b, a, p in factors)
    return out


def kernel(q, terms, D, k, x, y):
    """Eight coefficients in dD dk dU dV, including the common factor."""
    D, k, x, y = map(Q, (D, k, x, y))
    W = (1 + D**2) / k - 1
    Z = k - 1
    U = x * W
    V = y * Z
    assert W > U > 0 and Z > V > 0
    m = (q - 3) // 2
    out = [Q(0)] * 8
    for (a, b, i, l, e, f, g, h), p in terms:
        scale = p * U ** (m - b) * V ** (m - a) * (W - U) ** f * (Z - V) ** g
        pol = integrate_j(
            m + 1 - e,
            m + 1 - h,
            a + b + e - 2 * m - 1,
            2 * m - a - b - e - f - g,
            U,
            V,
            Z,
            W,
        )
        for j, t in enumerate(radial(i, l, q, D, k)):
            for h, r in enumerate(pol):
                out[4 * j + h] += scale * t * r
    return [2 * z / (2359296 * k) for z in out]


def closure():
    U, V, W, Z, D, k, t, j = s.symbols("U V W Z D k t j")
    P = Z * W
    J = Z + W
    T = J + P
    N = U * V
    B = U + V
    F = J * N - P * B
    G = N - P
    L = N + B - T
    A = N + j * (T - N)
    R = N + j * B
    M = P + j * J
    assert s.expand(s.resultant(A, R, j) + N * L) == 0
    assert s.expand(s.resultant(M, R, j) - F) == 0
    assert s.expand(s.resultant(A, M, j) + T * G) == 0
    rowR = [U, U - W, N, B, N + B, F, L]
    rows = [
        rowR,
        rowR,
        [U, U - W, F, G],
        [U, U - W, N, G, L, N - T],
        [U, U - W, B, N - T],
    ]
    q = 1 + D**2
    w0 = q / k - 1
    z0 = k - 1
    E = s.symbols("E")
    kbase = [s.S.Zero, s.S.One, q, 1 + s.I * D, 1 - s.I * D]
    krows = [
        kbase
        + [
            -q,
            E,
            -E,
            q / 2,
            q / (1 - D**2),
            q**2,
            q * (1 + s.I * D),
            q * (1 - s.I * D),
        ],
        kbase + [-q, 1 - D**2, E, -E],
        kbase + [E, -E],
        kbase + [E, -E, q / 2, q / (1 - D**2), q / (1 + D), q / (1 - D)],
        kbase,
    ]
    ip = s.I * D
    vrows = [
        [0, Z, W, -1, -W, -W / (1 + W), ip, -ip, T],
        [0, Z, W, -1, -W / (1 + W), P / J],
        [0, Z, W, P / J],
        [0, Z, W, -1, T, T / W, ip, -ip],
        [0, Z, -W, ip, -ip, T / W],
    ]
    DD = 2 * t / (1 - t**2)
    EE = (1 + t**2) / (1 - t**2)
    assert s.cancel(EE**2 - 1 - DD**2) == 0
    counts = []
    xlimits = set()
    final = {t, t - 1, t + 1, t + s.I, t - s.I}

    def down(x):
        return s.cancel(s.sympify(x).subs({W: w0, Z: z0}))

    def rationalize(x):
        return s.cancel(x.subs({D: DD, E: EE}))

    @cache
    def finish(x):
        for a in s.cancel(x).as_numer_denom():
            for f, m in s.Poly(a, t, domain=s.QQ_I).factor_list()[1]:
                if f.degree():
                    r = f.monic()
                    assert r.degree() <= 4
                    final.add(r.as_expr())

    fields = {V: s.QQ_I.frac_field(k, D), k: s.QQ_I.frac_field(t)}

    @cache
    def remove(x, var, roots):
        # Divide the numerator and denominator directly in the rational function field.
        K = fields[var]
        for a in x.as_numer_denom():
            if not a:
                continue
            p = s.Poly(a, var, domain=K)
            for b in roots:
                if not p.degree():
                    break
                while p.eval(b) == 0:
                    p = p.exquo(s.Poly(var - b, var, domain=K))
            assert not p.degree(), (p, roots)

    for h, (row, vr, kr) in enumerate(zip(rows, vrows, krows)):
        vals = [V, V - Z, W, Z, J, T]
        for a in row:
            if h == 0 and a == F:
                continue
            vals.append(a.diff(U))
        for a, b in combinations(row, 2):
            if h == 1 and F not in (a, b) and not {a, b}.issubset({U, U - W, N, N + B}):
                continue
            vals.append(s.resultant(a, b, U))
        vv = tuple(down(x) for x in vr)
        kk = tuple(rationalize(x) for x in kr)
        lead = []
        for f in vals:
            if not f:
                continue
            z = down(f)
            remove(z, V, vv)
            lead.extend(s.Poly(p, V).LC() for p in z.as_numer_denom())
        kvals = (
            lead
            + [a - b for a, b in combinations(vv, 2)]
            + [down(x) for x in [Z, W, J, T, P, 1 + W]]
        )
        for z in kvals:
            z = rationalize(z)
            if not z:
                continue
            remove(z, k, kk)
            for f in z.as_numer_denom():
                finish(s.Poly(f, k).LC())
        for a, b in combinations(kk, 2):
            finish(a - b)
        for a in kk:
            v = s.cancel((a - 1) / DD**2)
            num, den = v.as_numer_denom()
            if den.subs(t, 0):
                xlimits.add(num.subs(t, 0) / den.subs(t, 0))
        counts.append([len(vals), len(vv), len(kk)])
    assert xlimits == {0, 1, 2, -1, s.S.Half}
    return dict(
        checks_V_k_by_row=counts,
        first_constants=sorted(map(str, xlimits)),
        final_polynomials=sorted(map(str, final)),
    )


def check():
    jacobians()
    legs = radial_check()
    alphabets = closure()
    terms = graph()
    rows = {}
    for q in terms:
        samples = []
        for point in [
            (1, "4/3", "1/2", "1/2"),
            ("4/3", "5/4", "1/3", "1/4"),
            (2, "3/2", "2/5", "3/4"),
        ]:
            samples.append(
                dict(
                    point=point,
                    coefficients=list(map(str, kernel(q, terms[q], *point))),
                )
            )
        rows[q] = dict(
            terms=len(terms[q]),
            sha256=sha256(
                json.dumps(terms[q], separators=(",", ":")).encode()
            ).hexdigest(),
            examples=samples,
        )
    return dict(
        radial_primitives=legs,
        partial_fractions=integrate_j.cache_info().misses,
        alphabets=alphabets,
        channels=rows,
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
