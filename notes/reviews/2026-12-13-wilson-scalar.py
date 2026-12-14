"""Independent prism-side triangle audit via Hermite reduction and convergent sums."""

from pathlib import Path
import json, sys
import sympy as s
from sympy.integrals.rationaltools import ratint_ratpart

HERE = Path(__file__).resolve().parent
root = HERE.parents[1] / "explore/line-defects/4d-cs-crossing/chambers"
sys.path.insert(0, str(root))
from triangle import numerator


def rational():
    sha, (X, H, Y, P) = numerator(1)
    table = json.loads((root / "resistance.json").read_text())
    assert sha == table[1]["channels"][1]["sha256"]
    a, b, c, d, e, f, g, h, z = s.symbols("a b c d e f g h z")
    reduced = s.Poly(P.subs({a: 0, c: 1, e: z}) / (-768), d)
    assert reduced.degree() == 1
    assert not s.cancel(
        P + 768 * c * (a + c) * reduced.as_expr().subs(z, e + a * c / (a + c))
    )
    A, B, C = s.symbols("A B C")
    r, Z, x, t = s.symbols("r Z x t")
    R = A * B + A * C + B * C
    q = 1 - r - B
    trans = {f: R / B, g: R / C, h: R / A, z: r, b: q - A}
    P1, P0 = reduced.all_coeffs()
    # p+q=1 already imposed.
    H0 = H.subs({a: 0, e: z})
    T = Y.subs({a: 0, c: 1, d: 0, e: z})
    assert not s.cancel(((H0 - X) / X).subs(trans))
    assert not s.cancel((T / X).subs(trans) - (1 - q) * q - C)
    G = s.factor(
        ((3 * P0 + 2 * (T / X) * P1) / X**5).subs(trans) * R**3 / (A * B * C) ** 2
    )
    U = 1 + Z * x
    V = 1 + Z * x**2
    L = Z * x * (1 - x)
    B0 = (1 - r) * Z * x / U
    q0 = (1 - r) / U
    val = s.cancel(Z * G.subs({A: t * q0, B: B0, C: q0 * Z * (1 - x) / U}))
    # Integrate t by Euclidean division.
    num, den = map(lambda y: s.Poly(y, t), val.as_numer_denom())
    assert den.degree() == 1
    assert not s.cancel(den.eval(1) * L - den.eval(0) * U)
    p, rem = num.div(den)
    base = sum(p.nth(j) / (j + 1) for j in range(p.degree() + 1))
    weight = s.cancel(rem.as_expr() / den.LC())

    def hermite(expr):
        K = s.QQ.frac_field(r, Z)
        f, g = map(lambda y: s.Poly(y, x, domain=K), s.cancel(expr).as_numer_denom())
        q, r0 = f.div(g)
        A, B = ratint_ratpart(r0, g, x)
        A = s.cancel(A + q.integrate().as_expr())
        assert not s.cancel(A.diff(x) + B - expr)
        return A, s.cancel(B)

    P, hlog = hermite(weight)
    delta = s.cancel(P.subs(x, 1) - P.subs(x, 0))
    W = P - P.subs(x, 0) - x * delta
    Q, hbase = hermite(base - W * (U.diff(x) / U - L.diff(x) / L))
    rational = s.cancel(Q.subs(x, 1) - Q.subs(x, 0) + delta)
    assert not s.cancel(rational - (1 - r) * (r + Z) / (1 + Z))
    gamma = 3 * (2 * r**2 + 5 * r * Z + r + 2) / 2
    assert not s.cancel(hbase + (delta * (1 + Z) / Z - gamma) * Z / U)
    C0 = 3 * r * (5 * r + 1) / 2
    D0 = 12 * r - 3
    A0 = 4 * r**2 + 2 * r + 9
    B0 = 10 * r + 5
    assert not s.cancel(
        hlog
        - 3 * (1 - r) * Z / U
        - ((A0 + B0 * Z - 6 * (1 - r)) * Z * x + C0 + D0 * Z) / V
    )
    # Substitute w before integrating g by parts.
    w = s.symbols("w")
    vals = {Z: w**2 - r}
    H = w**2 + 1 - r
    gv = s.integrate(s.cancel(2 * (A0 + B0 * Z).subs(vals) / w**4), w)
    # F derivative by using y=sqrt(Z/(r+Z)).
    y = s.symbols("y")
    fv = s.integrate(2 * ((1 - y * y) * C0 + r * y * y * D0) / r**2, y)
    fv = s.cancel(s.cancel(fv / y).subs(y**2, (w**2 - r) / w**2) / w)
    v0 = 2 * rational.subs(vals) / w**4
    v1 = -2 * delta.subs(vals) / w**4 + w * (gv + fv) / H
    v2 = 2 * gamma.subs(vals) / w**4 - w * gv / (w**2 - r)
    assert not s.cancel(v0 - 2 / w**2 + 2 / H)
    assert not s.cancel(v1 - 9 * r**2 / w**4 + 19 * r / w**2 + 8 * (2 * r - 1) / H)
    assert not s.cancel(
        v2
        - 3 * (1 - r) * (3 * r + 2) / w**4
        - (19 * r**2 + 2 * r - 6) / (r * w**2)
        - 2 * (8 * r**2 + 4 * r + 3) / (r * (w**2 - r))
    )
    return sha


def angular():
    z, t, p, W, L, K = s.symbols("z t p W L K", real=True)
    r = (z + 1 / z + 2) / 4
    uv = (z - 1 / z) / (4 * s.I)
    v = 1 - r
    M = p * p - t * t
    body = (M - t * r / uv) * (
        2 * v
        - 2 * t * uv
        + 6 * r * v * (L - 1)
        - 38 * r * v * L
        - 8 * (2 * r - 1) * uv * K
        + 2 * (3 * r + 2) * (v - t * uv)
        + 2 * (19 * r**2 + 2 * r - 6) * t * uv / r
        + 2 * (8 * r**2 + 4 * r + 3) * v * M / r
    )
    # Integrate the secant and tangent pieces once.
    rem = s.cancel(
        body - 6 * M * M / r + 18 * M * t * uv / r + 6 * (p * p - 3 * t * t) * L
    )

    def terms(expr):
        for (j, n), u in s.Poly(s.cancel(expr * z**2), t, z).terms():
            yield j, n - 2, u

    def primitive(j, n):
        if n == 0:
            return t ** (j + 1) / (j + 1)
        return (t**j - (j * primitive(j - 1, n) if j else 0)) / (2 * s.I * n)

    # Fubini for K by integrating its entire rational weight automatically.
    G = sum(u * z**n * primitive(j, n) for j, n, u in terms(rem.diff(K)))
    assert not s.cancel(G.diff(t) + 2 * s.I * z * G.diff(z) - rem.diff(K))
    reduced = s.cancel(rem.subs(K, 0) - 2 * G * L)

    def endpoint(j, n):
        f = primitive(j, n)
        return f.subs(t, p) * s.Integer(-1) ** n - f.subs(t, 0)

    plain = sum(u * endpoint(j, n) for j, n, u in terms(reduced.subs(L, 0)))

    def h(n, d=1):
        return sum(s.Rational(1, j**d) for j in range(1, n + 1))

    def integral(j, n):
        if n == 0:
            assert j in (0, 2)
            return 0 if j == 0 else -p * W / 2
        b = abs(n)
        if j == 0:
            return (-1) ** (b + 1) * p / (2 * b)
        if j == 1:
            return s.I * (-1) ** b * p * h(b - 1) / (2 * n)
        assert j == 2
        return (
            (-1) ** (b + 1)
            * p
            * (
                p**2 / (6 * b)
                + h(b - 1) / (2 * b**2)
                + (h(b, 2) + h(b - 1, 2)) / (4 * b)
            )
        )

    weighted = 0
    for j, n, u in terms(reduced.diff(L)):
        assert u.is_real if not j % 2 else (s.I * u).is_real
        weighted += u * integral(j, n)
    final = s.expand(-(plain + weighted) / (p * 11520))
    vals = list(
        map(str, [final.subs({p: 0, W: 0}), final.coeff(W), final.coeff(p, 2) / 4])
    )
    assert vals == ["29/184320", "-1/1440", "-11/276480"]
    return dict(
        plain=str(s.expand(plain / p)),
        log_cosine=str(s.expand(weighted / p)),
        pi2_d=vals,
    )


if __name__ == "__main__":
    results = angular()
    results["numerator"] = rational()
    assert (
        results["pi2_d"]
        == json.loads((root / "triangle_scalar.json").read_text())["pi2_d"]
    )
    print(json.dumps(results, indent=2))
