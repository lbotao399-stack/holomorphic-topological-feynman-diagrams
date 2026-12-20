"""Green-Schwarz sign check, Codex M5 heat reviewer, 2026-12-20.
Place beside m5_heat.py. Standard library only. No file access beyond the import.
"""

from fractions import Fraction
from itertools import combinations_with_replacement

from m5_heat import (
    BASIS,
    P,
    S,
    Z,
    act,
    add,
    bracket2,
    combinations,
    dot,
    koszul,
    mul,
    parity,
    product,
    skew,
    sub,
    tensor,
    wedge,
)


def det(a, b, c):
    return dot(a, wedge(b, c))


def shift(a, b):
    """(psi, beta). Representatives are skew already before imposing dB=0."""
    g, p, x, u = a
    h, q, y, v = b
    if "XAO".index(g) > "XAO".index(h):
        return mul(-1, shift(b, a))
    r = tuple(Fraction(z, 2) for z in sub(q, p))
    if g == h == "X":
        return (0, 0, *mul(-dot(p, x) * dot(q, y), r))
    if g == h == "A":
        return (0, 0, *mul(2 * (2 * x[0] * y[0] + x[1] * y[2] + x[2] * y[1]), r))
    if g == h == "O":
        z = add(
            add(mul(det(p, q, y), x), mul(det(p, q, x), y)),
            mul(det(sub(p, q), x, y), r),
        )
        return (0, 0, *mul(skew(u, v), z))
    if g == "X" and h == "O":
        return (*mul(det(p, q, y) * dot(p, x), v), *Z)
    if g == "A" and h == "O":
        return (*mul(2 * det(p, q, y), act(x, v)), *Z)
    return (0, 0, *Z)


def closed(a, b):
    w = shift(a, b)
    return (*w[:2], *wedge(add(a[1], b[1]), w[2:]))


def dshift(a, b, c):
    z = [0] * 5
    for g, h, k, s in (
        (a, b, c, 1),
        (b, a, c, -((-1) ** (parity(a) * parity(b)))),
        (c, a, b, (-1) ** (parity(c) * (parity(a) + parity(b)))),
    ):
        v = closed(h, k)
        for (i, j), x in tensor(g, add(h[1], k[1])).items():
            z[i] += s * (-1) ** parity(g) * x * v[j]
    for g, h, k, s in (
        (a, b, c, -1),
        (a, c, b, (-1) ** (parity(b) * parity(c))),
        (b, c, a, -((-1) ** (parity(a) * (parity(b) + parity(c))))),
    ):
        for w in bracket2(g, h):
            z = add(z, mul(s, closed(w, k)))
    return z


def square(t, sgn=1):
    z = 0
    for order, s in [((0, 1, 2, 3), 1), ((0, 2, 1, 3), -1), ((0, 3, 1, 2), 1)]:
        a, b, c, d = [t[i] for i in order]
        x = shift(a, b)
        y = shift(c, d)
        z += (
            s
            * koszul(order, t)
            * (det(x[2:], add(c[1], d[1]), y[2:]) + sgn * skew(x, y))
        )
    return z


def dsquare(t, sgn=1):
    z = 0
    for i, j in combinations(range(5), 2):
        rem = tuple(k for k in range(5) if k not in (i, j))
        s = (-1) ** (i + j - 1) * koszul((i, j, *rem), t)
        for b in bracket2(t[i], t[j]):
            z += s * square((b, *(t[k] for k in rem)), sgn)
    return Fraction(z, 2)


if __name__ == "__main__":
    n = 0
    for sec in combinations_with_replacement("XAO", 3):
        for idx in product(*(BASIS[g] for g in sec)):
            t = tuple((g, q, x, u) for g, q, (x, u) in zip(sec, P, idx))
            assert not any(dshift(*t))
            n += 1
    assert n == 702
    print("closed linear shift, all 702 basis components PASS")
    a = tuple(("A", p, P[0], ()) for p in P)
    assert square(a) == -48
    print("Cartan", square(a))
    t = a[:3] + (("O", P[0], P[0], S[0]), ("O", sub(P[3], P[0]), P[1], S[1]))
    assert dsquare(t) == 0 and dsquare(t, -1) == 16
    print("five-input CE differential", dsquare(t), "wrong mixed sign", dsquare(t, -1))
