"""Exact sixth-length identities, pole restrictions and endpoint test."""

from itertools import combinations
import json
from pathlib import Path
import sympy as s


def main():
    A, B, C, x, t = s.symbols("A B C x t", positive=True)
    k = B + C
    h = A + B
    D = A * B + C * h
    tests = {}

    def check(name, diff):
        assert s.cancel(diff) == 0, (name, diff)
        tests[name] = tests.get(name, 0) + 1

    shifts = (0, h, D / C, D / (A + C), D / k)
    allowed = {A, B, C, h, k, A + C, A - B, D}
    for a, b in combinations(shifts, 2):
        for term in s.fraction(s.cancel(b - a)):
            for q, n in s.factor_list(term)[1]:
                assert any(
                    s.expand(q - v) == 0 or s.expand(q + v) == 0 for v in allowed
                ), q
        check("separation", s.cancel(b - a) - b + a)
    for r in range(-12, 13):
        check("h", h * s.diff(h**r, A) + h**r / 2 - (s.Rational(1, 2) + r) * h**r)
        check("B", B * s.diff(B**r, B) + B**r / 2 - (s.Rational(1, 2) + r) * B**r)
    for r in range(1, 13):
        check(
            "pole",
            h * s.diff(A**-r, A)
            + A**-r / 2
            + r * B * A ** (-r - 1)
            - (s.Rational(1, 2) - r) * A**-r,
        )
    check("angle", D - A * k / 2 - (k * A + 2 * B * C) / 2)
    check("angle", D + A**2 - h * (A + C))
    check("angle", D + B**2 - h * k)
    g = s.sqrt(B) / (A * s.sqrt(h))
    check("transport", (s.diff(g, B) + s.diff(A * g / B, A)) / g)
    check(
        "transport",
        A / B - A * (s.diff(D, B) + A * k / B) / (2 * D) - A * C * h / (2 * B * D),
    )
    check("transport", D - k * (A + C) + C**2)
    check("transport", s.diff(s.log((x + C) / (x - C)), x) + 2 * C / (x * x - C * C))
    poles = (0, -B, -C, -B * C / k, B)
    for a, b, c in zip(
        poles, (B, 0, B - C, B**2 / k, 2 * B), (C, C - B, 0, C**2 / k, k)
    ):
        check("squared", a + B - b)
        check("squared", a + C - c)
    for a, r in zip(poles, (C, None, C**2 / (C - B), 0, (B + 2 * C) / 2)):
        if r is not None:
            check("squared", k - B**2 / (a + B) - r)
    inv = B**2 / (k - x**2) - B
    check("squared", s.diff(inv, x) / (x * (inv + B)) - 2 / (k - x**2))
    u = (1 + t) / (1 - t)
    check("control", 2 * u * u - 1 - (1 + 6 * t + t * t) / (1 - t) ** 2)
    check(
        "control",
        u * u * s.diff(u, t) / (u * u - 1) ** 3 - (1 - t * t) ** 2 / (32 * t**3),
    )
    check("control", -2 * s.diff(u, t) / (u * u - 1) ** 2 + (1 - t) ** 2 / (4 * t * t))
    V = (t * t - t**-2) / 64
    R = 1 + 6 * t + t * t
    check("control", s.diff(V, t) - 1 / (16 * t) - (1 - t * t) ** 2 / (32 * t**3))
    check(
        "control",
        V * (s.diff(R, t) / R + 2 / (1 - t))
        + s.diff((1 / t - t) / 8, t)
        + 3 / R
        + (1 - t) ** 2 / (4 * t * t),
    )
    b = 3 + 2 * s.sqrt(2)
    check("control", (t + b) * (t + 6 - b) - R)
    check("control", u.subs(t, s.Rational(1, 5)) - s.Rational(3, 2))
    census = json.loads((Path(__file__).parent / "five_lengths.json").read_text())
    return dict(
        checks=tests,
        cores=len(census["cores"]),
        rank=census["ranks"],
        initial=census["placements"],
        ordered=census["orders"],
        dimension=8,
        control="4*pi/3*(H(1)-H(1/5))",
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
