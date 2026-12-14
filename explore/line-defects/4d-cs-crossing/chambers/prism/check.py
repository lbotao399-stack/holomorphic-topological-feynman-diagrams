"""Triangular prism Wilson channels. Rational coefficients and cyclotomic closure."""

from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json, runpy, sys
import sympy as S

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import resistance

adjacent = runpy.run_path(str(HERE.parent / "square-adjacent" / "check.py"))
radial = adjacent["radial"]


def graph():
    key, X, H, Y, channels, rows = list(resistance.cores())[5]
    assert key == (
        (1, 2),
        (1, 3),
        (1, 4),
        (2, 3),
        (2, 5),
        (3, 6),
        (4, 5),
        (4, 6),
        (5, 6),
    )
    assert H == X
    a, b, c, d, E, F, r, s, t = X.context().gens()
    L = r * s + t * (r + s)
    den = r * s * t
    d0 = 1 - E - F
    im = [
        a * den,
        b * den,
        c * den,
        d0 * den,
        (E - r) * den,
        (F - s) * den,
        L * r * t,
        L * s * t,
        L * r * s,
    ]
    A = d0 * E
    B = d0 * F
    C = E * F + c + t
    Delta = (a + A) * (b + B) + (a + b + A + B) * C
    assert X.compose(*im) == L**2 * den
    assert Y.compose(*im) == L**2 * den**3 * Delta
    cases = {}
    for (p, q), (expected, n, gcd) in zip(channels, [(9, 14820, 96), (7, 2330, 192)]):
        assert q == expected and len(p) == n and p.content() == gcd
        m = (q - 3) // 2
        assert p.compose(b, a, c, d, F, E, s, r, t) == p
        terms = sorted((tuple(map(int, u)), int(v)) for u, v in p.terms())
        assert all(
            sum(u) == 4 * m
            and max(u[:3]) <= m
            and max(u[6:]) <= m + 1
            and sum(u[6:]) <= 2 * m + 3
            for u, v in terms
        )
        cases[q] = terms
    return cases


@cache
def first(u, e, n, E, s, t):
    """Integrate r^u(E-r)^e / (r(s+t)+st)^n dr from 0 to E."""
    out = [0, 0]
    p = s * t
    z = E * (s + t) + p
    for j in range(u + 1):
        for h in range(e + 1):
            scale = comb(u, j) * comb(e, h) * (-p) ** (u - j) * (-1) ** h * z ** (e - h)
            v = j + h - n + 1
            if v:
                out[0] += scale * (z**v - p**v) / v
            else:
                out[1] += scale
    return tuple(a / (s + t) ** (u + e + 1) for a in out)


def kernel(q, terms, x, k, y, u, v):
    """Four coefficients before s,t,y,k,x primitives, k denotes lambda."""
    x, k, y, u, v = map(Q, (x, k, y, u, v))
    assert all(0 < h < 1 for h in [x, k, y, u, v])
    m = (q - 3) // 2
    w = k / y
    d = x**4
    F = (1 - d) / (1 + k**2)
    E = k**2 * F
    D = x**2 * F * w
    xi = F * (w**2 - k**2) / (1 + k**2)
    C = xi + E * F
    A = d * E
    B = d * F
    s = u * F
    t = v * xi
    assert (A + C) * (B + C) == D**2 + C**2
    out = [0] * 4
    angular = {}
    for (a, b, c, l, e, f, g, h, i), p in terms:
        if (a, b) not in angular:
            scale = (D**2 / C) ** (a + b + 2) / D**q
            angular[a, b] = tuple(
                z * scale for z in radial(a, b, q, D / C, (B + C) / C)
            )
        scale = (
            p
            * (xi - t) ** c
            * d**l
            * (F - s) ** f
            * s ** (m + 1 - g)
            * t ** (m + 1 - i)
        )
        vals = first(m + 1 - h, e, 2 * m + 3 - g - h - i, E, s, t)
        for n, co in enumerate(angular[a, b]):
            for r, beta in enumerate(vals):
                out[2 * n + r] += scale * co * beta
    return [z * x**3 * k**3 * F**2 / (73728 * (1 + k**2) ** 2 * y**3) for z in out]


def first_checks(terms):
    cases = set()
    for q in terms:
        m = (q - 3) // 2
        for (a, b, c, l, e, f, g, h, i), p in terms[q]:
            cases.add((m + 1 - h, e, 2 * m + 3 - g - h - i))
    E = S.symbols("E")
    for s, t in [(2, 3), (1, 4)]:
        for u, e, n in cases:
            a, b = first(u, e, n, E, S.Integer(s), S.Integer(t))
            # Differentiating the integral in the moving upper limit.
            z = E * (s + t) + s * t
            if e:
                c, d = first(u, e - 1, n, E, S.Integer(s), S.Integer(t))
                c, d = e * c, e * d
            else:
                c, d = E**u / z**n, 0
            assert S.cancel(a.diff(E) + b * (s + t) / z - c) == 0
            assert S.cancel(S.diff(b, E) - d) == 0
            assert S.cancel(a.subs(E, 0)) == 0
    return len(cases)


def closure():
    E, F, s, t, xi, k, x, y = S.symbols("E F s t xi k x y")
    G = E * s + t * (E + s)
    # Slopes and resultants of s,s-F,s+t,G.
    H = E * F / (E + F)
    for a in [s, s - F, s + t, G]:
        assert a.diff(s) in (1, E + t)
    for a, b in combinations([s, s - F, s + t, G], 2):
        z = S.Poly(S.resultant(a, b, s), t)
        for v in [0, -E, -F, -H]:
            while not S.cancel(z.eval(v)):
                z = S.Poly(S.cancel(z.as_expr() / (t - v)), t)
        assert z.degree() == 0

    # Every difference among t letters only introduces E,F,E+F,E-F or xi minus a root.
    def pairs(row):
        return [a - b for a, b in combinations(row, 2)]

    base = [S.S.Zero, -E, -F, -H, xi]
    test = E * F * (E + F) * xi * (xi + E) * (xi + F) * ((E + F) * xi + E * F)
    for a in pairs(base):
        for p in S.cancel(a).as_numer_denom():
            assert not S.rem((test * (E - F)) ** 2, p, E, F, xi)

    d = x**4
    w = k / y
    f = (1 - d) / (1 + k**2)
    e = k**2 * f
    u = f * (w**2 - k**2) / (1 + k**2)
    A = d * e
    B = d * f
    C = e * f + u
    D = x**2 * f * w
    assert S.cancel(A * B + (A + B) * C - D**2) == 0
    assert S.cancel((A + C) * (B + C) - C**2 - D**2) == 0
    jac = S.Matrix([d, e, u]).jacobian([x, k, y]).det()
    assert S.cancel(jac + 16 * x**3 * k**3 * f**2 / (y**3 * (1 + k**2) ** 2)) == 0
    assert S.cancel(C / D - (w**2 - d * k**2) / (x**2 * w * (1 + k**2))) == 0
    samples = [u, u + e, u + f, u + e * f / (e + f), A + C, B + C, C]
    expected = [
        w**2 - k**2,
        w**2 + k**4,
        w**2 + 1,
        w**2,
        w**2 + d * k**4,
        w**2 + d,
        w**2 - d * k**2,
    ]
    for a, b in zip(samples, expected):
        assert S.cancel((1 + k**2) * a / f - b) == 0

    ip = S.I
    yletters = [S.S.Zero, S.S.One, -S.S.One, 1 / x**2, -1 / x**2]
    for r in [ip / k, ip * k, ip / (x**2 * k), ip * k / x**2]:
        yletters.extend([r, -r])
    kletters = [S.S.Zero]
    for z in [ip, 1 / x, x, ip * x, ip / x, ip * x**2, ip / x**2]:
        kletters.extend([z, -z])
    kletters.extend([S.S.One, -S.S.One])
    fields = {y: S.QQ_I.frac_field(k, x), k: S.QQ_I.frac_field(x)}

    @cache
    def divide(a, v):
        K = fields[v]
        carry = 1
        for p in a.as_numer_denom():
            if not p:
                continue
            z = S.Poly(p, v, domain=K)
            carry *= z.LC()
            for root in (yletters if v == y else kletters):
                if not z.degree():
                    break
                while z.eval(root) == 0:
                    z = z.exquo(S.Poly(v - root, v, domain=K))
            assert z.degree() == 0, p
        return S.cancel(carry)

    factors = set()

    @cache
    def finish(a):
        for p in a.as_numer_denom():
            if not p:
                continue
            z = S.Poly(p, x, domain=S.QQ_I)
            if z.degree():
                M = z.sqf_part().monic()
                assert not S.Poly(x * (x**24 - 1), x, domain=S.QQ_I).rem(M), p
                for f, n in M.factor_list()[1]:
                    factors.add(str(f.monic().as_expr()))

    for h in samples + [D, 1 + k**2, f, e, x, k, y, 1 - y, 1 + y]:
        finish(divide(divide(S.cancel(h), y), k))
    for h in pairs(yletters):
        finish(divide(S.cancel(h), k))
    for h in pairs(kletters):
        finish(S.cancel(h))
    # Initial y constants at k=0, splitting the small and fixed letters.
    for row in [
        [S.S.Zero, S.S.One, -S.S.One, 1 / x**2, -1 / x**2],
        [S.S.Zero, S.S.One, ip, -ip, ip / x**2, -ip / x**2, ip * x**2, -ip * x**2],
    ]:
        for h in pairs(row):
            finish(S.cancel(h))
    return dict(
        y_letters=len(yletters),
        lambda_letters=len(kletters),
        last_factors=sorted(factors),
    )


def check():
    adjacent["jacobians"]()
    legs = adjacent["radial_check"]()
    alphabets = closure()
    terms = graph()
    n = first_checks(terms)
    out = {}
    for q in terms:
        samples = []
        for point in [
            ("1/2", "1/2", "1/2", "1/2", "1/2"),
            ("2/3", "1/3", "1/2", "2/3", "1/4"),
        ]:
            samples.append(
                dict(
                    point=point,
                    coefficients=list(map(str, kernel(q, terms[q], *point))),
                )
            )
        out[q] = dict(
            terms=len(terms[q]),
            sha256=sha256(
                json.dumps(terms[q], separators=(",", ":")).encode()
            ).hexdigest(),
            examples=samples,
        )
    return dict(
        radial_primitives=legs, star_primitives=n, alphabets=alphabets, channels=out
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
