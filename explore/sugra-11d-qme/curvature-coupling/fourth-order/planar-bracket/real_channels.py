"""Angular zeroes at second order in sigma_3 squared, holding sigma_2 fixed."""

from itertools import combinations
from math import prod
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
u, v, w = sp.symbols("u v w")
pi2 = sp.Symbol("pi2")
P = u + v + w
Q = u**2 + v**2 + w**2 - u * v - v * w - w * u
H = (3 * u - P) * (3 * v - P) * (3 * w - P)
bases = {
    6: [P**4, P**2 * Q, P * H, Q**2],
    7: [P**5, P**3 * Q, P**2 * H, P * Q**2, Q * H],
}
F = sp.Rational
B3 = F(-323, 675675)
B4 = F(-6200209, 45831035250)


def logs(file):
    return (HERE / file).read_text().splitlines()


def atan(q, n):
    return sum(F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(n))


low = (16 * atan(5, 32) - 4 * atan(239, 13)) ** 2
high = (16 * atan(5, 33) - 4 * atan(239, 12)) ** 2
assert 9 < low < high < 10 and high - low < F(1, 10**44)


def sign(c):
    c = sp.sympify(c)
    assert sp.degree(c, pi2) in (0, 1) or c == 0
    if not c:
        return 0
    x = sp.sign(c.subs(pi2, low))
    assert x and x == sp.sign(c.subs(pi2, high))
    return int(x)


def jac(m, n):
    # Three signed pairings on (y,z,x,0), with independent square roots.
    a, b, c = sp.symbols("a b c")
    t = ((a + b) / 2, (a - c) / 2, (b - c) / 2, 0)
    delta = prod(i - j for i, j in combinations(t, 2))
    assert (
        sp.expand(64 * delta - (a * a - b * b) * (a * a - c * c) * (b * b - c * c)) == 0
    )
    y, z, x, _ = t
    val = 0
    for _ in range(3):
        val += x**m * (y - z) ** n
        if m != n:
            val += x**n * (y - z) ** m
        x, y, z = y, z, x
    out = 0
    for (i, j, k), coef in sp.Poly(sp.cancel(val / delta), a, b, c).terms():
        assert not (i % 2 or j % 2 or k % 2)
        out += coef * u ** (i // 2) * v ** (j // 2) * w ** (k // 2)
    return out


def columns(k):
    rec = logs("projections.log")
    start = rec.index("QME, J1, (J3) " + str(k)) + 1
    rows = [list(map(F, l.split())) for l in rec[start : start + k - 2]]
    return [
        sp.expand(sum(c * x for c, x in zip(col, bases[k], strict=True)))
        for col in zip(*rows, strict=True)
    ]


def unmarked():
    q, j = columns(6)
    assert j == jac(1, 13)
    a, b = next(l.split()[1:] for l in logs("soft_distinct.log") if l.startswith("u6 "))
    u6 = F(a) + F(b) * pi2
    K = sp.expand(q - u6 * j)
    check = 0
    for l in logs("soft_distinct.log"):
        if l.startswith("K6 "):
            _, i, a, b = l.split()
            check += bases[6][int(i)] * (F(a) + F(b) * pi2)
    assert sp.expand(check - K) == 0
    mixed = jac(7, 7)
    assert sp.expand(256 * mixed + 7 * Q**2) == 0
    tree = sp.expand(B3**2 * mixed + u6 * j)
    two = sp.expand(-tree - K)
    q7, j7, j3 = columns(7)
    assert j7 == jac(1, 15) and j3 == jac(3, 13)
    two7 = sp.expand(-q7 - B3 * B4 * jac(7, 9))
    return K, tree, two, j, two7


def ordered(f):
    g = f.subs({u: u + v + w, v: v + w}, simultaneous=True)
    poly = sp.Poly(g, u, v, w)
    return [
        "".join(
            {1: "+", -1: "-", 0: "0"}[
                sign(poly.coeff_monomial((i, j, poly.total_degree() - i - j)))
            ]
            for j in range(poly.total_degree() - i, -1, -1)
        )
        for i in range(poly.total_degree(), -1, -1)
    ]


def bounds(f, rho, l, h, sgn):
    g = f.subs({v: 1, w: rho})
    assert sign(g.subs(u, l)) == -sgn and sign(g.subs(u, h)) == sgn
    print("w/v", rho, "bracket", l, h)


def slope(two, two7):
    # At a simple root of two, the derivative is -two7 / (P * two').
    for k, sgn in [(F(1, 500), -1), (F(3, 500), 1)]:
        val = two7 + k * P * two.diff(u)
        res = sp.Poly(sp.resultant(two.subs(v, 1), val.subs(v, 1), u), w)
        assert res.degree() == 20 and res.count_roots(0, 1) == 0
        # Test at w=0 on an isolating interval for the root at u>1.
        g = sp.Poly(val.subs({v: 1, w: 0}), u)
        assert g.count_roots(F(19357, 10000), F(19358, 10000)) == 0
        assert sign(g.eval(F(19357, 10000))) == sgn
        print(
            "two loop slope test",
            k,
            "resultant degree",
            res.degree(),
            "roots",
            0,
            "sign",
            sgn,
        )


def replay():
    K, tree, two, j, two7 = unmarked()
    assert sp.expand(K + tree + two) == 0
    for n, f, rows in [
        ("four loops", K, ["-", "--", "---", "----", "-----"]),
        ("two loops", two, ["+", "++", "+--", "----", "-----"]),
        ("tree", tree, ["-", "++", "+++", "++++", "+++++"]),
        ("J1,13", j, ["+", "++", "+++", "++++", "+++++"]),
        ("two loops w derivative", two.diff(w), ["-", "--", "---", "----"]),
        ("tree w derivative", tree.diff(w), ["+", "++", "+++", "++++"]),
    ]:
        actual = ordered(f)
        print(n, *actual)
        assert rows == actual
    for n, f, sgn, pairs in [
        ("two loops", two, 1, (19357, 42166)),
        ("tree", tree, -1, (48843, 101498)),
    ]:
        print(n)
        for rho, l in enumerate(pairs):
            bounds(f, rho, F(l, 10000), F(l + 1, 10000), sgn)
    q = two.subs({w: 0, v: 1}) * 2025844012586394000000
    assert (
        sp.expand(
            q
            - 11615740901623 * (u**4 + 1)
            + 16173516742217 * (u**3 + u)
            + 6962190415355 * u**2
        )
        == 0
    )
    slope(two, two7)


if __name__ == "__main__":
    assert __debug__
    replay()
