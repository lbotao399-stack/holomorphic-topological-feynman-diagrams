"""K_{3,3} Wilson coefficient from a pair of upside-down stars."""

from fractions import Fraction as Fr
from hashlib import sha256
from pathlib import Path
import json, runpy, sys
import sympy as S

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import resistance

adjacent = runpy.run_path(str(HERE.parent / "square-adjacent" / "check.py"))
opposite = adjacent["opposite"]
radial = adjacent["radial"]
split = opposite["split"]


def graph():
    key, X, H, Y, (b, d), rows = list(resistance.cores())[6]
    assert key == (
        (1, 2),
        (1, 3),
        (1, 4),
        (2, 5),
        (2, 6),
        (3, 5),
        (3, 6),
        (4, 5),
        (4, 6),
    )
    assert H == X and b is None and d[1] == 7
    p = d[0]
    assert p.content() == 32 and len(p) == 3972
    a, b, c, u, U, v, V, w, W = X.context().gens()
    assert p.compose(a, b, c, U, u, V, v, W, w) == p
    assert p.compose(b, a, c, v, V, u, U, w, W) == p
    L = u * v + v * w + w * u
    M = U * V + V * W + W * U
    P = u + U
    Q = v + V
    R = w + W
    D2 = P * Q + Q * R + R * P
    den = L * M
    order = (a * den, b * den, c * den, u * M, U * L, v * M, V * L, w * M, W * L)
    assert X.compose(*order) == D2 * den
    assert Y.compose(*order) == den**3 * (
        1 + a * (Q + R) + b * (P + R) + c * (P + Q) + D2 * (a * b + a * c + b * c)
    )
    terms = sorted((tuple(map(int, m)), int(z)) for m, z in p.terms())
    for m, z in terms:
        assert sum(m) == 8 and max(m[:3]) <= 2 and max(m[3:]) <= 3
        assert sum(m[3::2]) <= 5 and sum(m[4::2]) <= 5
    return terms


def kernel(terms, k, x, y, s, t):
    """Order: 1, elementary logarithm, arctangent, product. k means lambda."""
    k, x, y, s, t = map(Fr, (k, x, y, s, t))
    assert k > 0 and all(0 < z < 1 for z in [x, y, s, t])
    Q = 1 / (1 + k**2)
    P = 1 - Q
    D = k * Q / x
    R = D**2 - P * Q
    c = y**-2 - 1
    A = P / D**2
    B = Q / D**2
    C = R / D**2 + c
    delta = 1 / (D * y)
    assert delta**2 == A * B + (A + B) * C
    E = P * s / R
    F = Q * s * t / R
    G = P * (1 - s) / R
    T = Q * (1 - s * t) / R
    out = [0] * 4
    for (a, b, j, d, e, f, g, h, i), p in terms:
        m = d + f + h - 2
        n = e + g + i - 2
        poly, r0, r1 = split(h, i, m, n, E + F, G + T, E * F, G * T)
        co = p * c**j * E**d * G**e * F**f * T**g * R ** (5 - m - n)
        co *= delta**-7 * (delta**2 / C) ** (a + b + 2)
        for l, z in enumerate(radial(a, b, 7, delta / C, (B + C) / C)):
            out[2 * l] += co * z * (poly + 2 * r0)
            out[2 * l + 1] += co * z * 2 * r1
    return [z * k * P * Q**3 * s / (147456 * x * y**3 * D**8) for z in out]


def closure():
    k, x, y, t, z = S.symbols("k x y t z")
    Q = 1 / (1 + k**2)
    P = 1 - Q
    D = k * Q / x
    R = D**2 - P * Q
    A = P / D**2
    B = Q / D**2
    c = 1 / y**2 - 1
    C = c + R / D**2
    delta = 1 / (D * y)
    assert not S.cancel(A * B + (A + B) * C - delta**2)
    assert not S.cancel((A + C) * (B + C) - C**2 - delta**2)
    assert not S.cancel(C - 1 / y**2 + x**2)
    assert not S.cancel(A + C - 1 / y**2 - k**2 * x**2)
    assert not S.cancel(B + C - 1 / y**2 - x**2 / k**2)
    jac = S.Matrix([P, R, c]).jacobian([k, x, y]).det()
    assert not S.cancel(jac - 8 * k * Q**2 * D**2 / (x * y**3))
    Z = S.cancel(P / R)
    W = S.cancel(Q / R)
    d0 = S.cancel(D / R)
    assert not S.cancel(Z + W + Z * W - d0**2)
    q0 = 1 + d0**2
    k0 = 1 + Z
    end = k0 / k**2
    ip = S.I
    assert not S.cancel(end - (q0 - k0) / (k0 - 1))
    assert not S.cancel(end - k0 * Q / P)
    xletters = [0, 1, -1, ip * k, -ip * k, ip / k, -ip / k]
    yletters = [
        0,
        1,
        -1,
        1 / x,
        -1 / x,
        ip * k / x,
        -ip * k / x,
        ip / (k * x),
        -ip / (k * x),
    ]
    roots = [0, end, -k0, -1, -q0, -1 + ip * d0, -1 - ip * d0]
    init = [0, 1, 1 + W / Z, 1 + W / (Z * (1 + W))]

    def pairs(row):
        from itertools import combinations

        return [p - q for p, q in combinations(row, 2)]

    fields = {x: S.QQ_I.frac_field(k), y: S.QQ_I.frac_field(k, x)}

    def strip(a, var, allowed):
        K = fields[var]
        coeff = S.S.One
        for p in a.as_numer_denom():
            if not p:
                continue
            z = S.Poly(p, var, domain=K)
            coeff *= z.LC()
            for root in allowed:
                if not z.degree():
                    break
                while z.eval(root) == 0:
                    z = z.exquo(S.Poly(var - root, var, domain=K))
            assert not z.degree(), (a, z)
        return S.cancel(coeff)

    def finish(a):
        for p in S.cancel(a).as_numer_denom():
            if not p:
                continue
            d = S.Poly(p, k, domain=S.QQ_I).sqf_part()
            assert not S.Poly(k * (k**4 - 1), k, domain=S.QQ_I).rem(d)

    for f in [A, B, C, A + C, B + C, delta, c, 1 / y]:
        finish(strip(strip(S.cancel(f), y, yletters), x, xletters))
    facts = (
        pairs(roots)
        + pairs(init)
        + pairs(yletters)
        + [Z, W, d0, P, Q, D, R, x, 1 + W, Z + W, 1 + Z, 1 + d0**2]
    )
    for f in facts:
        finish(strip(S.cancel(f), x, xletters))
    for f in pairs(xletters) + pairs([0, 1, -(k**2)]) + pairs([0, 1, 1 + 1 / k**2]):
        finish(f)
    assert all(S.limit(S.cancel(q / end), x, 0) == -(k**2) for q in roots[2:])
    assert not S.cancel(S.limit(S.cancel(init[3]), x, 0) - 1 - 1 / k**2)
    return dict(factors=len(facts), last="k*(k^4-1)")


def check():
    checks = closure()
    checks["internal_factors"] = opposite["closure"]()
    checks["angular_primitives"] = adjacent["radial_check"]()
    terms = graph()
    cases = [((h, i, 0, 0, d, f, e, g), 0) for (a, b, c, d, e, f, g, h, i), p in terms]
    checks["folded_primitives"] = opposite["residues"](cases)
    samples = []
    for point in [
        ("1/2", "1/2", "1/2", "1/2", "1/2"),
        ("3/2", "1/3", "1/2", "2/3", "1/3"),
        (1, "2/3", "3/4", "1/4", "2/3"),
    ]:
        samples.append(
            dict(point=point, coefficients=list(map(str, kernel(terms, *point))))
        )
    return dict(
        sha256=sha256(json.dumps(terms, separators=(",", ":")).encode()).hexdigest(),
        terms=len(terms),
        checks=checks,
        examples=samples,
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
