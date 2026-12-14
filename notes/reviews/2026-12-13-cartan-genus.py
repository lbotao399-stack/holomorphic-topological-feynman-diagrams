"""An independent circular integral for the third angular moment."""

from pathlib import Path
import json
from flint import arb, acb, ctx
import sympy as sp

root = Path(__file__).resolve().parents[2]
cartan = root / "explore/five-d-cs-costello/order-six/cartan"


def symbolic():
    a, k, z = sp.symbols("a k z", positive=True)
    L = k * k * (1 + a * a) + a * a
    s, t = sp.sqrt(1 + k * k), sp.sqrt(1 + a * a)
    value = sp.atan(a * s / k) - sp.atan(a / (k * t))
    v = [
        L * (1 - z) - (1 + k * k) * (1 + a * a * (1 - z)) + (1 + k * k * z),
        sp.diff(value, a) - k * (s - 1 / t) / L,
        value.subs(a, 0),
    ]
    A, B, C = sp.symbols("A B C", positive=True)
    h = A + B
    D = A * B + C * h
    v.extend([D + A * A - h * (A + C), D + B * B - h * (B + C)])
    for x, y in ((A, B), (B, A)):
        b = x / sp.sqrt(D)
        q = sp.sqrt(A * B / (C * h))
        v.extend(
            [
                b * b * (1 + q * q) / (q * q) - x / y,
                b * b / (q * q * (1 + b * b)) - x * C / (y * (x + C)),
            ]
        )
    r = sp.symbols("r", positive=True)
    lam = (r * r - 1) / sp.sqrt(1 + r**4)
    v.extend(
        [
            sp.diff(lam, r) / lam - 2 * r / (r * r - 1) + 2 * r**3 / (1 + r**4),
            lam * lam / (2 * (1 - lam * lam)) - (r - 1 / r) ** 2 / 4,
        ]
    )
    for f in v:
        assert sp.cancel(f) == 0
    return len(v)


def floor(value):
    return int((value * 10**70).floor().unique_fmpz())


def test(A, B, C):
    A, B, C = map(arb, (A, B, C))
    pi = arb.pi()
    h = A + B
    k = (A * B / (C * h)).sqrt()
    d = (A * B + C * h).sqrt()

    def integrand(z, analytic):
        s, t = z.sin(), z.cos()
        a, b = A * t / d, B * t / d
        den = 1 + (k * s) ** 2
        if analytic and (not abs(a.imag) < 1 or not abs(b.imag) < 1 or den.contains(0)):
            return acb(arb.nan())
        return 2 * k * t * (pi / 2 - a.atan() - b.atan()) / den

    entry = acb.integral(integrand, 0, pi / 2)
    answer = pi * (
        k.atan()
        + (A * C / (B * (A + C))).sqrt().atan()
        + (B * C / (A * (B + C))).sqrt().atan()
        - pi / 2
    )
    assert entry.overlaps(answer) and floor(entry.real) == floor(answer)
    return floor(answer)


def outer():
    z = arb(2).sqrt()
    r = 2 - arb(3).sqrt()
    pi = arb.pi()
    symbolic = (
        pi
        * z
        * (
            3 * pi**2 / 32
            + r.log() * arb(2).log() / 2
            - r.polylog(2)
            + (-r * r).polylog(2) / 4
        )
    )

    def integrand(u, analytic):
        t = u.sin() / z
        if analytic and not abs(t) < 1:
            return acb(arb.nan())
        return 2 * t.asin() - u

    value = acb.integral(integrand, pi / 4, pi / 2) * pi * z
    assert value.overlaps(symbolic) and floor(value.real) == floor(symbolic)
    return floor(symbolic)


def main():
    ctx.prec = 360
    checks = {"equal": test(1, 1, 1), "special": test(2, 2, 1)}
    assert checks["special"] == floor(arb.pi() ** 2 / 12)
    for i, row in json.loads((cartan / "five_lengths.json").read_text())[
        "cores"
    ].items():
        A0, B, C = map(arb, row["first"][-3:])
        checks[i] = test(1 + A0, B, C)
    return dict(identities=symbolic(), scale_power=70, inner=checks, outer=outer())


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
