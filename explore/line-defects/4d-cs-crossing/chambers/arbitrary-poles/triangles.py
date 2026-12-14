"""Uniform triangular substitutions and pole sets for arbitrary shifts."""

import json
from itertools import combinations
from math import prod
from pathlib import Path
import sympy as S
from check import cotrees

I = S.I
a, b, c, d, e, f, g, h = S.symbols("a b c d e f g h")
A, B, C, P, Q, Z, x, y, t, j, z, s, w, u = S.symbols("A B C P Q Z x y t j z s w u")
R = A * B + B * C + C * A
jac = R**3 / (A * B * C) ** 2


def zero(v):
    assert not S.cancel(v)


def det(F, X):
    return S.Matrix(F).jacobian(X).det()


def graph(i):
    edges = json.loads(
        (Path(__file__).resolve().parents[1] / "resistance.json").read_text()
    )[i]["edges"]

    def poly(k):
        return sum(
            prod(v for n, v in enumerate((a, b, c, d, e, f, g, h)) if r >> n & 1)
            for r in cotrees(edges, k)
        )

    return [poly(k) for k in range(3)]


def strip(v, x, points):
    k, d = S.fraction(S.cancel(v))
    assert k
    for p in (k, d):
        f = S.Poly(p, x, extension=I)
        for a in points:
            while f.degree() > 0 and f.eval(a) == 0:
                f = f.exquo(S.Poly(x - a, x, extension=I))
        assert f.degree() == 0, f


def letters(points, var, end):
    rows = points + [q - p for p, q in combinations(points, 2)]
    for v in rows:
        if v != 0:
            strip(v, var, end)
    return len(rows) - points.count(0)


def first():
    X, H, Y = graph(1)
    T = b * z * X + b * h * (f + g) + z * f * (g + h) + f * g * h
    E = (b + z) * X + g * (f + h)
    zero(X - f - g - h)
    zero(H - (E + (a - a * c / (a + c)) * X).subs(z, e + a * c / (a + c)))
    zero(Y - (a + c) * (T + d * E).subs(z, e + a * c / (a + c)))
    zero(det([s + w, w * (s + w) / s], [s, w]) - (1 + w / s) ** 2)
    tr = {f: R / B, g: R / C, h: R / A, b: Q - A, z: P - B}
    zero(det([R / B, R / C, R / A], [A, B, C]) - jac)
    zero(X.subs(tr) - R**2 / (A * B * C))
    zero((E / X).subs(tr) - P - Q)
    zero((T / X).subs(tr) - P * Q - C * (P + Q))
    U = 1 + x * Z
    V = 1 + x * x * Z
    L = Z * x * (1 - x)
    q = (1 - t) / U
    tr = {P: 1 - q, Q: q, A: q * j, B: q * Z * x, C: q * Z * (1 - x) / U}
    zero((P - B).subs(tr) - t)
    zero(R.subs(tr) - q * q * (j * V + L) * Z / U)
    zero((P * Q + C).subs(tr) - q * (t + Z) / U)
    zero(det([1 - q, q * Z * (1 - x) / U], [x, Z]) - q * q * Z / U**2)
    zero(V + L - U)
    root = 2 * h / (1 + h * h)
    complement = (1 - h * h) / (1 + h * h)
    sqrtZ = 2 * root * y / (1 - y * y)
    zero(root**2 + complement**2 - 1)
    zero(root**2 + sqrtZ**2 - (root * (1 + y * y) / (1 - y * y)) ** 2)
    zero((u**2 / (1 - u * u) + t) * (1 - u * u) - u * u * (1 - t) - t)
    # Eliminate the fraction and then x. At a positive s=sqrt(Z),
    # all moving x poles tend to infinity as s tends to zero.
    fourth = [0, 1, -1, I, -I]
    xi = letters([0, 1, -1 / s**2, I / s, -I / s], s, [0, I, -I])
    v = (1 + I * h) / (1 - I * h)
    moving = [v, -v, 1 / v, -1 / v]
    for m in moving:
        zero(1 + sqrtZ.subs(y, m) ** 2)
    yi = letters(fourth + moving, h, fourth)
    ui = letters([0, 1, -1, I * root / complement, -I * root / complement], h, fourth)
    return [xi, yi, ui]


def second():
    X, H, Y = graph(2)
    T = a * b * X + a * g * (e + f) + b * f * (e + g) + e * f * g
    zero(X - e - f - g)
    zero(H - (a + b) * X - e * (f + g))
    zero(Y - (c + d) * (T + h * H) - c * d * H)
    zero(Y.subs({c: s * w, d: s * (1 - w)}) - s * (T + (h + s * w * (1 - w)) * H))
    tr = {e: R / C, f: R / B, g: R / A, a: P - A, b: Q - B}
    zero(det([R / C, R / B, R / A], [A, B, C]) + jac)
    zero(X.subs(tr) - R**2 / (A * B * C))
    zero((H / X).subs(tr) - P - Q)
    zero((T / X).subs(tr) - P * Q - C * (P + Q))
    zero(R.subs(A, P) - (P + C) * (B + P * C / (P + C)))
    q = 1 - P
    # The new B letters and endpoints have differences with
    # divisors C, C+P, C+q, C+P*q times constants.
    bpts = [0, q, -C, -P * C / (P + C)]
    cpts = [0, -P, -q, -P * q]
    count = 0
    for l, r in combinations(bpts, 2):
        for v in S.fraction(S.cancel(l - r)):
            poly = S.Poly(v, C, domain=S.QQ.frac_field(P))
            for p in cpts:
                while poly.degree() > 0 and S.cancel(poly.eval(p)) == 0:
                    poly = poly.exquo(S.Poly(C - p, C, domain=poly.domain))
            assert poly.degree() == 0
            strip(poly.as_expr(), P, [0, 1])
        count += 1
    return [count, letters(cpts, P, [0, 1, S.Rational(1, 2)])]


if __name__ == "__main__":
    print(json.dumps(dict(first=first(), second=second()), indent=2))
