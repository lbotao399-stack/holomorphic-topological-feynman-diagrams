"""Graph 1 in the b channel. All polynomial checks use exact rationals."""

from math import prod
import json
import sympy as S
from resistance import canonical, density, digest, moved, shapes


def numerator(channel=0):
    edges = ((0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (3, 5), (4, 5))
    count = 0
    total = 0
    for i, g, wt in shapes():
        if i not in (204, 228):
            continue
        for pair, row, n, x, h, y, weights in density(g, wt):
            key, perms = canonical(row, g.l, pair)
            if key != edges:
                continue
            count += 1
            coeff = 2359296 * weights[channel] / len(perms)
            assert coeff.denominator == 1
            for perm in perms:
                X, H, Y = (moved(v, perm) for v in (x, h, y))
                total += coeff.numerator * (moved(n, perm) / Y)
    assert count == 4
    p = total / Y
    a, b, c, d, e, f, g, h = S.symbols("a b c d e f g h")

    def polynomial(v):
        return sum(
            int(r) * prod(z ** int(m) for z, m in zip((a, b, c, d, e, f, g, h), u))
            for u, r in v.terms()
        )

    return digest(p), [polynomial(t) for t in (X, H, Y, p)]


def check():
    checks = []

    def zero(expr):
        assert S.cancel(expr) == 0
        checks.append(1)

    sha, (X, H, Y, V) = numerator()
    a, b, c, d, e, f, g, h, z, x, y, u, v, k, r, t, n, l = S.symbols(
        "a b c d e f g h z x y u v k r t n ell"
    )
    zero(X - f - g - h)
    reduced = (V / 384).subs({a: 0, c: 1, e: z})
    P0 = reduced.subs(d, 0)
    P1 = reduced.expand().coeff(d, 1)
    H0 = (b + z) * X + g * (f + h)
    T = b * z * X + b * h * (f + g) + z * f * (g + h) + f * g * h
    p = a * c / (a + c)
    zero(H - H0.subs(z, e + p) - (a - p) * X)
    zero(Y - (a + c) * (T + d * H0).subs(z, e + p))
    zero(V - 384 * c * (a + c) * (P0 + d * P1).subs(z, e + p))
    pp, s = S.symbols("p s")
    zero(
        S.Matrix([pp + s, pp * (pp + s) / s]).jacobian([s, pp]).det()
        - (1 + pp / s) ** 2
    )
    zero(S.diff(S.log(1 + z / s) - z / (s + z), z) - z / (s + z) ** 2)
    D = x * y + x + y
    transform = {z: h * (f * x - g) / X, b: f * (h * y - g) / X}
    zero(T.subs(transform) * X - f**2 * h**2 * D)
    zero(H0.subs(transform) - f * h * (x + y))
    E = (
        -(u**2) * (10 * D + 6 * y * y)
        + u * (15 * x * x * y + 15 * x * x + 3 * x * y * y + 3 * x * y - 12 * y * y)
        + 12 * x * x * y * y
        + 21 * x * y * (x + y)
    )
    value = S.factor(((3 * H0 * P0 + 2 * T * P1) / X / (f * h) ** 3).subs(transform))
    zero(value.subs({g: 1, f: 1 / u, h: 1 / v}) - u * E / (u + v + u * v) ** 2)
    zero(S.diff(v / (u + v + u * v), v) - u / (u + v + u * v) ** 2)
    zero(S.Matrix([l * n, (1 - l) * n, (l - r) * n]).jacobian([n, l, r]).det() - n**2)
    # Strip sqrt(k)/(ell*(1-ell))^(3/2) after n -> k.
    W = r + (1 - r) * t
    G = S.factor(
        (y * E / (u + y + u * y)).subs({x: l * n, y: (1 - l) * n, u: (l - r) * n})
    )
    G = S.factor(
        G.subs(n, k / ((1 - k) * l * (1 - l)))
        * (l * (1 - l)) ** 3
        * (1 - k) ** 3
        / k**3
    )
    # The remaining ell Jacobian and square roots give W/(r*(1-r)*t)
    # after removing the displayed sqrt(r*(1-r)/t).
    A = 2 * (2 * r + 1) / r
    B = A / r
    C = -(1 - r) * B
    F = -4 * (1 - r) / r
    zero(
        S.factor(G.subs(l, r / W) * W / (r * (1 - r) * t))
        - (A + B * t + C * t * t / W + F * t * t / W**2) / (1 - k * t)
        - 6
        - 3 / W
    )
    P, L, O = S.symbols("P L O")
    J = P**2 - O - r * L
    inner = (
        4
        * (
            A / 2
            + B * (P**2 / 2 - 1)
            + C * (O / 2 - 1 + r * L) / (1 - r)
            + F * (L / 2 - (L - (1 + L) / 2) / (1 - r))
        )
        + 8
        + 4 * L
    )
    zero(inner - 4 * ((2 * r + 1) * J / r**2 + (r - 1) * L / r + 4 - 1 / r))
    # t now denotes theta, w its tangent.
    w = S.Symbol("w")
    M = P**2 - t * t
    r = 1 / (1 + w * w)
    J = M - t / w
    s2 = 2 * w * r
    c2 = 2 * r - 1
    body = (2 * r + 1) * J**2 * w**2 - J * t * (1 - r) * w + J * (1 - r) * (4 * r - 1)
    cosine = [-(M**2) + M / 2 + t * t / 2, -M / 2]
    sine = [-(3 * t * M + t) / 2, -t / 2]
    zero(
        body
        + 4 * M * t * w
        - M * M * (1 + w * w)
        - t * M * w
        - 5 * t * t / 2
        - cosine[0] * c2
        - cosine[1] * (2 * c2 * c2 - 1)
        - sine[0] * s2
        - sine[1] * (2 * s2 * c2)
    )

    def c_int(poly, j):
        return -s_int(S.diff(poly, t), j) / (2 * j) if poly else 0

    def s_int(poly, j):
        if not poly:
            return 0
        return (
            poly.subs(t, 0) - (-1) ** j * poly.subs(t, P) + c_int(S.diff(poly, t), j)
        ) / (2 * j)

    remainder = 5 * P**3 / 6 + sum(
        c_int(a, j) + s_int(b, j) for j, (a, b) in enumerate(zip(cosine, sine), 1)
    )
    zero(remainder - P * (40 * P**2 - 129) / 48)
    q = S.Symbol("zeta3")
    ans = S.expand(
        (8 * remainder + 12 * P * q).subs(P, S.pi / 2)
        * S.Rational(4 * 384, 2359296 * 15)
        / S.pi**3
    )
    zero(ans - (10 * S.pi**2 - 129 + 72 * q) / (276480 * S.pi**2))
    return dict(
        numerator=sha,
        identities=len(checks),
        pi2_b=[
            str(t)
            for t in (
                ans.subs(q, 0).expand().coeff(S.pi, -2),
                ans.coeff(q) * S.pi**2,
                ans.coeff(S.pi, 0),
            )
        ],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
