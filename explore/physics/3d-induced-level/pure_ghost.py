"""Symbolic checks and direct raw-jet cancellations for pure_ghost.md."""

from pathlib import Path
from math import comb
from fractions import Fraction as Q
import json
import runpy
import sympy as sp

L = runpy.run_path(
    str(Path(__file__).resolve().parents[3] / "notes/reviews/2026-12-13-d4lift.py")
)


def check_shifts():
    x, y, T, w, a, u, v = sp.symbols("x y T w a u v")
    c = (u + v) / 2
    J = sp.Function("J")
    delta = lambda f: f.subs(x, x + a) - f
    cross = lambda f: sp.expand(delta(f).subs(y, y + a) - delta(f))

    def mixed(k):
        return sp.expand(
            u * (k.subs({x: x + a, w: w + v * a}, simultaneous=True) - k.subs(x, x + a))
            + v * (k.subs(w, w - u * a) - k)
        )

    z = w - c * x
    assert mixed(z) == mixed(z**2) == 0
    r = u * v * (v * v - u * u)
    assert not sp.expand(mixed(z**3) - r * a**3 / 4)
    assert not sp.expand(mixed(z**4) - r * a**3 * (z - u * a / 2))
    kw = -(w**2) * J(x) / (2 * u * v)
    assert not sp.expand(
        mixed(kw) + w * a * delta(J(x)) + a**2 * (v * J(x + a) + u * J(x)) / 2
    )
    xi, eta = x - T / 2, y - T / 2
    hj = (xi**2 * J(y) - eta**2 * J(x)) / 2
    bj = a * (xi + a / 2) * delta(J(x))
    assert not sp.expand(
        cross(hj)
        - bj
        + bj.subs(x, y)
        + a * (xi + eta + a) * (delta(J(x)) - delta(J(x)).subs(x, y))
    )
    assert not sp.expand(bj + a**2 * (J(x + a) + J(x)) / 2 - a * delta(xi * J(x)))
    R = sp.Function("R")
    assert not sp.expand(
        cross(eta * R(x) - xi * R(y)) - a * (delta(R(x)) - delta(R(x)).subs(x, y))
    )
    return dict(cubic=str(r), shift_checks=7)


def moments(n):
    # Compare the scalar weights from the two-loop solver, including Wick /3.
    for j in range(1, n + 1):
        assert Q(comb(n, j - 1), j * (j + 1) * (n - j + 2)) == Q(
            comb(n, j), (j + 1) * (n - j + 1) * (n - j + 2)
        )
    rho = Q(3, (n + 1) * (n + 2) * (2 * n + 3))
    fan = L["fan"]
    vec = {}
    for j, k, e in ((1, 0, 1), (0, 1, -1)):
        for i, l, c in fan(j, n, k):
            L["add"](vec, (i - 1, l - 1), 3 * e * c)
    assert vec == {(n + 1, 0): rho, (0, n + 1): -rho}
    b = Q(1)
    for k in range(n):
        b *= Q(2 * k + 2, 2 * k + 5)
    tau = 3 * (Q(2, 2 * n + 3) + Q(2, 3) * b - Q(1, n + 1))
    assert 3 * L["tad"](n, 0) == tau
    assert tau + sum(
        Q((-1) ** j * comb(n, j) * 3, (j + 1) * (j + 2) * (2 * j + 3))
        for j in range(n + 1)
    ) / 2 + rho / 2 == Q(3, 2 * (n + 1))
    return rho, tau


def raw(n):
    # J(x)=x^n−(T−x)^n. Build (9) in untouched jets, one charge.
    B, C, X, Y = 0, 5, 1, 3
    P = {}
    G = {}
    intercept = {}
    for j in range(1, n + 1):
        L["word"](P, ((B, n - j), (B, 0), (C, 1 + j), (C, 1)), comb(n, j))
        L["word"](G, ((B, n - j), (X, 1), (Y, 0), (C, 1 + j)), comb(n, j))
        for h in range(n - j + 1):
            L["word"](
                G,
                ((B, 0), (X, 1 + h), (Y, n - j - h), (C, 1 + j)),
                comb(n, j) * comb(n - j, h),
            )
        L["word"](intercept, ((B, n - j), (X, 0), (Y, 0), (C, 1 + j)), 1)

    def output(w):
        ans = {}
        for m, z in w.items():
            L["plus"](ans, L["two"](m, (1, 0)), z)
        return ans

    tad, fan = output(P), output(G)
    assert not output(intercept)
    assert not L["plus"](dict(fan), tad)
    # Classical B U c c coefficients also have to vanish.
    err = {}
    for m, z in (P | G).items():
        for t, p in L["classical"](m, (1, 0)).items():
            if any(k == 0 for k, d in t):
                L["add"](err, t, p * z)
    assert not err
    return L["encode"](tad)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                mixed=check_shifts(),
                moments=[[str(x) for x in moments(n)] for n in range(17)],
                cancellations=[raw(n) for n in range(1, 13)],
            ),
            indent=2,
        )
    )
