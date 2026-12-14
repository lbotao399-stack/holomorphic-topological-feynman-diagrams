"""Exact one-plane restriction and finite-angle elliptic letters."""

from itertools import permutations
import json
import sympy as sp
from path_jets import check, x, y, z, s, v, t, G, Q, W, X, Y, T, S, Z, a, b


def conditional():
    c = sp.Symbol("c")
    rho = v * v / (W * Q)
    sigma2 = 1 - c * c
    e2 = 1 - c * c * rho
    # Check in natural relative-to-direct leaf coordinates first.
    A = sp.Matrix([[X, (Z - X - Y) / 2], [(Z - X - Y) / 2, Y]])
    B = sp.Matrix([[T, (Z - T - S) / 2], [(Z - T - S) / 2, S]])
    F = sp.Matrix(
        [
            [-s * v - s * y - v * y - v * z, -t * y + v * z],
            [-s * x + v * z, -t * v - t * x - v * x - v * z],
        ]
    )
    shift = -sp.Matrix([[s + v, t], [s, t + v]]) / W
    delta = sp.Matrix([[-1, 1]])
    check(*(A * shift - F), *(delta * shift + v / W * delta))
    # Precision = sigma^2 B + (e² - sigma²) times the metric on the first axis.
    check(*(B - F.T * shift - G / (W) * delta.T * delta))
    check((e2 - sigma2) * G * Q / Z - c * c * G / W)
    # Positions in the three slot orders relative to the direct exchange.
    common = sp.Matrix([[1, 0, -1], [0, 1, -1]])
    count = 0
    for word in permutations(range(3)):
        H = common * sp.eye(3)[:, [word[0], word[2]]] * sp.diag(-1, 1)
        d = delta * H
        M = H.T * B * H
        assert abs(H.det()) == 1
        check(M.det() - G * Q, (d * M.adjugate() * d.T)[0] - Z)
        assert min(d) >= 0 if word.index(0) < word.index(1) else max(d) <= 0
        if word.index(2) in (0, 2):
            # Which leaf has the direct exchange as its opposite extremum?
            off = (
                b if (word.index(2) == 0) == (word.index(0) < word.index(1)) else Z - b
            )
            check(M[0, 1] - off)
            j = 0 if word.index(2) == 0 else 1
            assert d[j] == 0
            check(M[j, j] - Z)
        count += 1
    return count


def elliptic():
    a, b, c, sigma, L, k, t = sp.symbols("a b c sigma L k t")
    quartic = (1 + a * a) ** 2 - c * c * (1 - a * a) ** 2
    disc = sp.factor(sp.discriminant(quartic, a))
    check(disc - 4096 * c**4 * (c - 1) ** 2 * (c + 1) ** 2)
    elliptic_k2 = quartic / ((1 - c * c) * (1 + a * a) ** 2)
    check(elliptic_k2 - 1 - 4 * c * c * a * a / ((1 - c * c) * (1 + a * a) ** 2))
    check(
        elliptic_k2
        - (1 - c * c / L**2).subs(L, (1 + a * a) / (1 - a * a)) / (1 - c * c)
    )
    # Verify the lifted letters modulo t²=k²-1.
    for sign in [1, -1]:
        for branch in [1, -1]:
            root = (sign * sp.I + branch * t) / k
            q = 2 * root - sign * sp.I * k * (1 - root**2)
            check(sp.rem(sp.together(q).as_numer_denom()[0], t**2 - k**2 + 1, t))
    # Angular primitive checked by differentiation in tan(psi).
    r = sp.Symbol("rho")
    s2 = 1 - c * c
    E2 = 1 - c * c * r
    primitive = ((1 - r) * sp.atan(t) + s2 * r * t / (1 + t * t)) / E2
    check((1 + t * t) * primitive.diff(t) - 1 + 2 * s2 * r * t * t / (E2 * (1 + t * t)))
    return {"quartic_discriminant": str(disc), "moving_letters": 4}


def half_plane():
    c, kappa, s, r, q, t, E, g, k, p, b = sp.symbols("c kappa s r q t E g k p b")
    sigma2 = 1 - c**2
    rho = kappa**2
    # Differentiate conditional angular mean with s=cos(phi).
    v = 1 - s**2
    g2 = 1 - r**2 * s**2
    # Divide means by sin(phi) and normalize by 4.
    raw = c * r / g * (1 - 2 * sigma2 * rho * v / E) - sigma2 * kappa / g**3 * (
        c * kappa * r * v + E
    )
    expected = kappa * (1 / g - 2 * sigma2 * g / E)
    derivative = (c * (1 - rho) * r - sigma2 * kappa * (g**2 - r**2 * s**2)) / (E * g)
    for expr in [raw - expected, derivative - expected]:
        check(sp.cancel(expr * g**3).subs({g**2: g2, E: 1 - r**2}).subs(r, c * kappa))
    # Compare algebraic arguments and the derivative in q.
    factor = (1 + sigma2 * q**2) / sigma2
    check(
        (q**2 + k**2 - r**2 * q**2 - (1 - r**2) * factor).subs(
            k**2, (1 - r**2) / sigma2
        )
    )
    argument = r * q / (sp.sqrt(1 - r**2) * sp.sqrt(factor))
    check(
        sp.simplify(
            (
                sp.diff(argument, q) / (1 + argument**2)
                - r * k**2 / ((q**2 + k**2) * sp.sqrt(1 - r**2) * sp.sqrt(factor))
            ).subs(k**2, (1 - r**2) / sigma2)
        )
    )
    # Hermite removal and the parameter derivative for the fixed quartic.
    f = (1 - b**2) ** 2 + 4 * sigma2 * b**2
    F = f.subs(b, p)
    rem = sp.cancel((F.diff(p) + f.diff(b)) / (2 * (b - p)) + (F - f) / (b - p) ** 2)
    check(rem - (b**2 - p**2))
    for d in range(1, 20):
        poly = (b - p) * f.diff(b) / 2 - d * f
        check(poly.subs(b, p) + d * F)
        poly = b**d * f.diff(b) / 2 + d * b ** (d - 1) * f
        check(sp.Poly(poly, b).LC() - (d + 2))
    return {"derivative_remainder": str(rem), "pole_orders": 19, "angular_checks": 4}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "orders": conditional(),
                "elliptic": elliptic(),
                "half_plane": half_plane(),
            },
            indent=2,
            sort_keys=True,
        )
    )
