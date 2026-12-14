"""Exact two-star pole field, residues, endpoint classes and two integral checks."""

from pathlib import Path
import json

import sympy as s
from triangle5 import controls

H, G, K, v, w, z, r = s.symbols("H G K v w z r", positive=True)
A = v + w
B = G + K - A
T = H * (G + K) + G * K
D = A * z + v * w
E = B * (H - z) + (G - v) * (K - w)
Q = H * A * B + B * v * w + A * (G - v) * (K - w)
delta = T * (T + 4 * v * (G - v))


def check(x):
    val = s.factor(x)
    assert val == 0, val


def endpoints():
    check(Q - (A * E + B * D))
    check(Q + (G + H) * w**2 - (T - 2 * H * v) * w - T * v + (H + K) * v**2)
    check(s.discriminant(Q, w) - delta)
    table = []
    for l in (0, H):
        product = s.expand((D * E).subs(z, l))
        # Divide out rational squares at the two interval ends, A, B, infinity.
        row = []
        for p in [0, K, -v, G + K - v, s.oo]:
            f = s.factor(product.coeff(w, 2) if p == s.oo else product.subs(w, p))
            cls = s.prod(a for a, m in s.factor_list(f, v)[1] if m % 2)
            assert s.degree(cls, v) <= 2
            row.append([str(f), str(cls) if f != 0 else None])
        table.append(row)
    return table


def conjugation():
    psi = H * (1 + r) ** 2 + r * r * K + G
    p = (1 + r) * T / psi

    def at_root(f):
        return f.subs({v: r * p, w: p}, simultaneous=True)

    check(at_root(Q))
    check(at_root(A) - (1 + r) ** 2 * T / psi)
    check(at_root(B) - (G - r * K) ** 2 / psi)
    check(at_root(D * E) + ((G - r * K) / (1 + r)) ** 2 * at_root(D) ** 2 / T)
    # A rational representative on the whole rank-two algebra Q(w)=0.
    residue = (G * w - v * K) * D / (w + v)
    numerator = s.expand(T * D * E * A**2 + ((G * w - v * K) * D) ** 2)
    check(s.rem(numerator, Q, w))
    # Any conjugate numerator p+q sqrt(delta) pairs to a base and
    # a single discriminant class. Check actual simple residues independently.
    records = []
    for i, h, g, k in [(1, 3, 5, 7), (4, 2, 9, 6), (5, 11, 8, 3)]:
        setting = {H: h, G: g, K: k, v: i}
        disc = int(delta.subs(setting))
        assert disc > 0 and not s.sqrt(disc).is_Integer
        roots = [
            (T - 2 * H * v + sgn * s.sqrt(delta)) / (2 * (G + H)) for sgn in [-1, 1]
        ]
        for l in (0, h):
            data = []
            for a in roots:
                position = s.factor(a.subs(setting))
                assert position < 0 or position > k
                values = {**setting, w: position, z: l}
                check(Q.subs(values))
                d = s.factor(residue.subs(values))
                check((D * E).subs(values) + d**2 / T.subs(values))
                x = s.radsimp((1 + position**2) / (s.diff(Q, w).subs(values) * d))
                data.append(x)
            even = s.simplify(sum(data) / 2)
            odd = s.simplify((data[1] - data[0]) / (2 * s.sqrt(disc)))
            assert even.is_Rational and odd.is_Rational
            records.append([i, h, g, k, l, disc, str(even), str(odd)])
    return records


def tests():
    P = E.subs(z, 0)
    M = H * (G - v) + K * (H + G - v)
    check(P - M + (H + G - v) * w)
    check(s.diff(w / P, w) - M / P**2)
    check(P.subs(w, K) - H * (G - v))
    check(s.diff(E / D, z) + Q / D**2)
    a, b = s.symbols("a b", positive=True)
    E0 = a * b + a + b
    ratios = {H: 1 / E0, G: a / E0, K: b / E0}
    beta = lambda x, y: s.gamma(x) * s.gamma(y) / s.gamma(x + y)
    half = s.Rational(1, 2)
    # Last exterior primitive, then b and a beta integrals.
    exterior = s.simplify((G * beta(1 + half, half) / s.sqrt(K * H)).subs(ratios))
    check(exterior - s.pi * a / (2 * s.sqrt(b)))
    factor = (
        exterior * E0 ** (-4 - 3 + s.Rational(15, 2) - s.Rational(3, 2)) / (1 + a) ** 2
    )
    check(factor - s.pi * a / (2 * s.sqrt(b) * E0 * (1 + a) ** 2))
    ten = s.simplify(factor * s.sqrt(b) * E0 * beta(half, half) / s.sqrt(a * (1 + a)))
    check(ten - s.pi**2 * s.sqrt(a) / (2 * (1 + a) ** s.Rational(5, 2)))
    result = [
        s.simplify(c * s.pi**2 * beta(1 + half, 1) / 2)
        for c in [s.Rational(8, 45), s.pi**2 / 40]
    ]
    assert result == [8 * s.pi**2 / 135, s.pi**4 / 120]
    return dict(inner=controls(), ten=str(ten), full=list(map(str, result)))


if __name__ == "__main__":
    marks = json.loads(Path(__file__).with_name("triangle5.json").read_text())["cores"][
        "0"
    ]["counts"]
    assert marks["outgoing"] == 5 and marks["opposite"] == 10
    print(
        json.dumps(
            dict(
                marks=marks, classes=endpoints(), residues=conjugation(), tests=tests()
            ),
            indent=2,
        )
    )
