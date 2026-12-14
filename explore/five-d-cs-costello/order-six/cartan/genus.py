"""Rational-function verification for triangle angle integration and conics."""

import json
from pathlib import Path
import sympy as sp

here = Path(__file__).resolve().parent


def transport():
    A, B, C, x = sp.symbols("A B C x", positive=True)
    k = B + C
    h = A + B
    D = k * A + B * C
    p = sp.sqrt(A * B / C)
    F = (x + B) / A

    def W(v):
        return sp.diff(v, A) + F * sp.diff(v, x)

    q = x + D / C
    kernel = p / sp.sqrt(x + h) / q
    z = (C * x + D) / sp.sqrt(D * x * (x + h))
    angle = sp.atan(z)
    derivative = (
        -(p * C)
        / (2 * sp.sqrt(D * x))
        * (k * x + D * B / A)
        / ((k * x + D) * ((A + C) * x + D))
    )
    test = [
        W(x + h) - (x + h) / A,
        W(q) - q / A,
        W(kernel) / kernel + F.diff(x),
        D * x * (x + h) + (C * x + D) ** 2 - (k * x + D) * ((A + C) * x + D),
        W(angle) * kernel - derivative,
        derivative
        + p * C / (2 * A * sp.sqrt(D * x)) * (k / (k * x + D) - C / ((A + C) * x + D)),
        F.subs(x, 0) * kernel.subs(x, 0) - p * B * C / (A * D * sp.sqrt(h)),
    ]
    terms = [
        sp.atan(sp.sqrt(A * B / (C * h))),
        sp.atan(sp.sqrt(A * C / (B * (A + C)))),
        -sp.atan(sp.sqrt(A * k / (B * C))),
    ]
    for t, f in zip(terms, [B / sp.sqrt(h), C / sp.sqrt(A + C), -sp.sqrt(k)]):
        test.append(t.diff(A) - p * C * f / (2 * A * D))
        assert sp.limit(t, A, 0, dir="+") == 0
    for value in test:
        assert sp.cancel(sp.expand_power_base(value)) == 0
    return len(test)


def conics():
    t, A, B, C, r, s = sp.symbols("t A B C r s", positive=True)
    f = sp.sqrt(1 + t * t)
    D = (B + C) * A + B * C
    test = [
        sp.asinh(t).diff(t) - 1 / f,
        sp.diff(sp.atan(s * f) / f, s) - 1 / (1 + s * s * (1 + t * t)),
        D + A * A - (A + B) * (A + C),
        D + B * B - (A + B) * (B + C),
        D / (A + B) - (B + C) + B * B / (A + B),
        (A + B) - D / (A + C) - A * A / (A + C),
        (A + B) - D / (B + C) - B * B / (B + C),
    ]
    for d in (B, C, C - B):
        u = (r - d / r) / 2
        v = (r + d / r) / 2
        test.extend([v * v - u * u - d, r - u - v, u.diff(r) - v / r])
    for expr in test:
        assert sp.cancel(expr) == 0
    return len(test)


def partial_fractions():
    x, h, b = sp.symbols("x h b", positive=True)

    def diff(r):
        return (x + h) * r.diff(x) + r / 2

    checks = 0
    for n in range(-18, 19):
        assert (
            sp.simplify(diff((x + h) ** n) - (n + sp.Rational(1, 2)) * (x + h) ** n)
            == 0
        )
        checks += 1
    for n in range(2, 19):
        value = diff((x + b) ** (1 - n)) * (x + b) ** n
        assert (
            sp.simplify(value - (1 - n) * (h - b) - (sp.Rational(3, 2) - n) * (x + b))
            == 0
        )
        checks += 1
    return checks


def control():
    u = sp.Symbol("u", positive=True)
    z = sp.atanh(1 / (sp.sqrt(2) * u))
    v = sp.asinh(1 / sp.sqrt(2 * u * u - 1))
    # Equal positive hyperbolic tangents.
    assert sp.simplify(sp.sinh(v) ** 2 - sp.tanh(z) ** 2 / (1 - sp.tanh(z) ** 2)) == 0
    primitive = -sp.pi * z * z / sp.sqrt(2)
    assert sp.simplify(primitive.diff(u) - 2 * sp.pi * z / (2 * u * u - 1)) == 0
    lower = primitive.subs(u, sp.sqrt(2))
    assert (
        sp.simplify(
            primitive.subs(u, sp.oo)
            - lower.rewrite(sp.log)
            - sp.pi * sp.log(3) ** 2 / (4 * sp.sqrt(2))
        )
        == 0
    )
    return "pi*log(3)^2/(4*sqrt(2))"


if __name__ == "__main__":
    census = json.loads((here / "five_lengths.json").read_text())
    print(
        json.dumps(
            dict(
                transport=transport(),
                conics=conics(),
                hermite=partial_fractions(),
                orders=census["orders"],
                sums=census["ranks"],
                control=control(),
            ),
            indent=2,
        )
    )
