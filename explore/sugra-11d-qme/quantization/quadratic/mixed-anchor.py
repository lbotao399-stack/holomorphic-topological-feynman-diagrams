"""Replay the compensated scalar action and regular bracket extraction over QQ."""

from functools import cache
from itertools import combinations
from math import factorial
from pathlib import Path
from runpy import run_path

from sympy import QQ
from sympy.polys.rings import ring

P, z, R, y, t, g, e = ring("z,R,y,t,g,e", QQ)
zero = P.zero
H = (
    2 * t
    + 3 * y**2
    - 5 * y * t
    + 7 * t**2
    + 11 * y**3
    + 13 * y**2 * t
    - 17 * y * t**2
    + 19 * t**3
    - 23 * y**4
    + 29 * y * t**3
)
Z = z * y + H


def truncate(a):
    # e^2 = 0 for the directional derivative.
    return a.coeff_wrt(e, 0) + e * a.coeff_wrt(e, 1)


def primitive(a):
    return P.from_dict(
        {
            (i, j, k, m + 1, a_g, v): c * QQ(1, m + 1)
            for (i, j, k, m, a_g, v), c in a.items()
            if v < 2
        }
    )


def binary(a, b):
    return a.diff(y) * b.diff(t) - a.diff(t) * b.diff(y)


def input_polynomials(tag):
    kind, p, r = tag
    if kind == "T":
        c = QQ(factorial(p) * factorial(r), factorial(p + r + 1))
        return zero, -c * z**p * y ** (p + r + 1)
    if kind == "V":
        return -(z ** (p + 2)) / (p + 2), zero
    assert kind == "H"
    return z**p * R ** (r + 1) / (r + 1), zero


def output(G, W, background):
    return G.compose(R, background).diff(z) + binary(background, W) + g * W.diff(z)


def action(tag, h):
    G, W = input_polynomials(tag)
    a = truncate(G.compose(R, z * y + h).diff(z))
    for j in range(int(max(0, a.degree(z), W.degree(z))), 0, -1):
        coeff = (
            a.coeff_wrt(z, j)
            + binary(h, W.coeff_wrt(z, j))
            + (j + 1) * g * W.coeff_wrt(z, j + 1)
        )
        W -= z ** (j - 1) * primitive(coeff)
    provisional = truncate(a + binary(z * y + h, W) + g * W.diff(z))
    assert not provisional.diff(z)
    boundary = provisional.coeff_wrt(t, 0)
    c0 = boundary.coeff_wrt(y, 0)
    cy = boundary.coeff_wrt(y, 1)
    return G - c0 * z - cy * R, W, provisional - c0 - cy * y


@cache
def column(tag):
    G, W, K = action(tag, H)
    assert output(G, W, Z) == K
    Xz, XR, Xy, Xt = G.diff(R), K - G.diff(z) - g * W.diff(z), W.diff(t), -W.diff(y)
    Xq = XR - y * Xz - Z.diff(y) * Xy - Z.diff(t) * Xt
    assert not Xq.rem(R - Z)
    assert not Xz.diff(z) + XR.diff(R) + Xy.diff(y) + Xt.diff(t)
    # Components of i_X F + K dz = d(G + g W).
    assert (K - XR, Xz, -g * Xt, g * Xy) == tuple(
        (G + g * W).diff(x) for x in (z, R, y, t)
    )
    return G, W, K


def project(G, boundary):
    """Eliminate low y powers at t=0. The remaining inputs use (4)."""
    start = boundary
    shift = zero
    while True:
        low = [(mon, c) for mon, c in boundary.items() if mon[2] <= mon[0]]
        if not low:
            break
        (p, _, m, _, v, _), c = max(low)
        term = c * g**v * z ** (p - m) * R**m
        shift += term
        boundary -= term.compose(R, Z.coeff_wrt(t, 0))
    assert start == boundary + shift.compose(R, Z.coeff_wrt(t, 0))
    lifted = G + g * shift
    K = zero
    for (p, r, i, j, v, h), c in lifted.items():
        assert i == j == h == 0
        if p + r >= 2:
            tag = ("H", p, r - 1) if r else ("V", p - 2, 0)
            K += g**v * c * (r or -p) * column(tag)[2]
    for (p, r, m, j, v, h), c in boundary.items():
        assert r == j == h == 0 and m > p
        tag = ("T", p, m - p - 1)
        K += (
            g**v
            * c
            * QQ(-factorial(m), factorial(p) * factorial(m - p - 1))
            * column(tag)[2]
        )
    return K, shift


def directional(tag, variation):
    return tuple(f.coeff_wrt(e, 1) for f in action(tag, H + e * variation))


def pair(i, j):
    G, W, K = column(i)
    B, Y, L = column(j)
    dB, dY, dL = directional(j, K)
    dG, dW, dK = directional(i, L)
    plane = G.diff(R) * B.diff(z) - G.diff(z) * B.diff(R)
    mixed = G.diff(R) * Y.diff(z) - B.diff(R) * W.diff(z)
    full = -binary(W, Y) + mixed - dY + dW
    restricted = full.compose(R, Z)
    assert not (full - restricted).rem(R - Z)
    # Compute the anchor commutator by dual numbers and compare to the
    # compensated Hamiltonian, before omitting any endpoint derivatives.
    assert output(plane - dB + dG, restricted, Z) == dK - dL
    boundary = (-binary(W, Y) + mixed).compose(R, Z).coeff_wrt(t, 0)
    assert boundary == restricted.coeff_wrt(t, 0)
    reconstructed, shift = project(plane, boundary)
    assert reconstructed == dK - dL
    return int(bool(mixed)), int(bool(shift)), int(bool(full - restricted))


def adjoint_pairs():
    here = Path(__file__).resolve().parent
    br = run_path(str(here / "../../curvature-coupling/fourth-order/pencils/mixed.py"))[
        "br"
    ]
    tags = (
        [("V", p, 0) for p in range(5)]
        + [("H", p, q) for p in range(5) for q in range(4) if p + q > 0]
        + [("T", p, q) for p in range(4) for q in range(8)]
    )
    inputs = {tag: [u.coeff_wrt(g, 0) for u in action(tag, zero)[:2]] for tag in tags}
    checks = 0
    for i, j in combinations(tags, 2):
        G, W = inputs[i]
        B, Y = inputs[j]
        plane = G.diff(R) * B.diff(z) - G.diff(z) * B.diff(R)
        mixed = G.diff(R) * Y.diff(z) - B.diff(R) * W.diff(z)
        boundary = (-binary(W, Y) + mixed).compose(R, z * y).coeff_wrt(t, 0)
        boundary = P.from_dict({m: v for m, v in boundary.items() if m[2] > m[0]})
        factor, tag = br(i, j)
        k = QQ(factor.numerator, factor.denominator)
        expected = tuple(k * u for u in input_polynomials(tag)) if k else (zero, zero)
        assert (plane, boundary) == expected
        checks += 1
    print("adjoint brackets at H=gamma=0", checks)


if __name__ == "__main__":
    adjoint_pairs()
    V = ("V", 1, 0)
    C = ("H", 2, 0)
    T = ("T", 1, 0)
    U = ("H", 0, 1)
    for tag, expected in [(V, g * t), (C, -3 * g * y * t), (T, -g * y**2 / 2)]:
        assert action(tag, zero)[2] == expected
    G, W, _ = action(U, zero)
    B, Y, _ = action(T, zero)
    reduced = (-binary(W, Y) + G.diff(R) * Y.diff(z) - B.diff(R) * W.diff(z)).compose(
        R, z * y
    )
    assert reduced.coeff_wrt(t, 0) == -3 * input_polynomials(("T", 1, 1))[1]
    print("rotation coefficients 3   base [H01,T10] = -3 T11")
    tags = [
        ("V", 0, 0),
        ("T", 0, 0),
        ("H", 1, 0),
        U,
        ("T", 0, 1),
        ("T", 0, 2),
        V,
        C,
        ("H", 1, 1),
        ("H", 0, 2),
        T,
        ("T", 1, 1),
        ("V", 2, 0),
        ("T", 2, 0),
    ]
    checks = [pair(i, j) for i, j in combinations(tags, 2)]
    counts = tuple(map(sum, zip(*checks)))
    assert all(counts)
    print("columns including bracket outputs", column.cache_info().currsize)
    print("compensated brackets", len(checks))
    print("nonzero mixed terms, polynomial shifts, discarded wedge parts", *counts)
