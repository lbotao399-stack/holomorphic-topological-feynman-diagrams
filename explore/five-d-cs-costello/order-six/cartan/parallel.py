"""Core 50 parallel stars, conic cut and quartic transport controls."""

from pathlib import Path
from itertools import permutations
import json
import sympy as sp

here = Path(__file__).resolve().parent
x, z, a, b, c, l, h1, h2, q, s, v, R = sp.symbols("x z a b c l h1 h2 q s v R")


def delta(u):
    d, e, f = u
    return d * e + e * f + f * d


def test_star():
    J = sp.Matrix([a, b, c]) / delta((a, b, c))
    assert sp.factor(J.jacobian([a, b, c]).det() * delta((a, b, c)) ** 3) == -1
    M = delta((h1, h2, q))
    V = M * sp.Matrix([1 / h2, 1 / h1, 1 / q])
    assert sp.factor(V.jacobian([h1, h2, q]).det() * (h1 * h2 * q) ** 2 / M**3) == -1
    assert sp.factor(sum(V) * h1 * h2 * q / M**2) == 1
    assert all(
        sp.factor(V[i] * V[j] / sum(V) - e) == 0
        for i, j, e in ((0, 2, h1), (1, 2, h2), (0, 1, q))
    )
    split = sp.Matrix([x, 1, z, a, b, c]) / l
    assert sp.factor(split.jacobian([x, z, a, b, c, l]).det() * l**7) in (-1, 1)


def test_network():
    data = json.loads((here / "fiber.json").read_text())["cores"]["50"]
    E = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][50]["edges"]
    lengths = {
        tuple(e): sp.Integer(i + 1)
        for i, e in enumerate(E)
        if not set(e) & set(data["triangle"])
    }
    assert len(lengths) == 9
    N = [8, 7, 9]
    arms = [sp.Matrix([lengths[k, u] for u in N]) for k in (0, 1)]
    Y = [w / delta(w) for w in arms]
    totals = sum(Y, sp.zeros(3, 1))
    D = delta(totals)
    A, B, C = totals / D
    U, V, W = A + lengths[3, 8], B + lengths[4, 7], lengths[3, 4]
    response = (U * W / (U + V + W), V * W / (U + V + W), C + U * V / (U + V + W))
    assert list(response) == list(map(sp.Rational, data["metric"]))
    val = (U + V + W) * D / (delta(Y[0]) * delta(Y[1]))
    assert val == sp.Rational(data["determinant"])
    # Reconstruct all stars in each order of conductance coordinates.
    for order in permutations(range(3)):
        lam = 1 / totals[order[1]]
        g = lam * sp.Matrix([totals[i] for i in order])
        j = lam * sp.Matrix([Y[0][i] for i in order])
        assert lam**2 * delta(g) * (U + V + W) / (delta(j) * delta(g - j)) == val
        for i, w in enumerate((j, g - j)):
            assert lam * w / delta(w) == sp.Matrix([arms[i][k] for k in order])
    return dict(
        sums=list(map(str, totals)),
        response=list(map(str, response)),
        cycle=int(val),
        orders=6,
    )


def quartic():
    t = 1 + x - s
    B = x + s - 1
    low = B - R
    zz = (R - x) * (1 - s + R) / t
    phi = (x - a) * (1 - s + a) + zz * t
    assert sp.factor(phi - (R - a) * (a - low)) == 0
    k = R * (s - low) / (s * (R - low))
    # v=a(s-low)/(s(a-low)) sends (0,s,low,R) to (0,1,infinity,k).
    A = s * low * v / (s * v - s + low)
    assert sp.factor(A * (s - low) / (s * (A - low)) - v) == 0
    T = sp.factor(
        (A.diff(v)) ** 2 * v * (v - 1) * (v - k) / (A * (s - A) * phi.subs(a, A))
    )
    assert not T.has(v)
    assert (
        sp.factor(
            k.diff(R) * s * (R - low) ** 2 - (2 * R**2 - 2 * R * B + B**2 - B * s)
        )
        == 0
    )
    assert sp.factor(zz.diff(R) * t - (2 * R - B)) == 0
    return dict(scale=str(T), derivative=str(sp.factor(k.diff(R))))


def conic():
    t, u, w = sp.symbols("t u w", positive=True)
    d1 = u + s * c
    d2 = w + t * (z - c)
    v2 = t * d1 / (s * d2)
    cut = (z + w / t - u / s) / 2
    assert sp.factor(v2.subs(c, cut)) == 1
    assert sp.factor(v2.diff(c) ** 2 * d1 * d2 / (v2 * (1 + v2) ** 2 * s * t)) == 1
    # Two other primitives for nonzero powers follow by rationalizing c.
    inv = (s * (w + t * z) * v * v - t * u) / (s * t * (1 + v * v))
    assert sp.factor(v2.subs(c, inv) - v * v) == 0
    W = s * (w + t * z) + t * u
    assert (
        sp.factor((d1 * d2).subs(c, inv) * (s * t) * (1 + v * v) ** 2 - W**2 * v * v)
        == 0
    )
    test = {
        x: sp.Rational(1, 2),
        z: 2,
        s: sp.Rational(3, 4),
        t: sp.Rational(3, 4),
        u: sp.Rational(1, 8),
        w: sp.Rational(1, 8),
    }
    assert cut.subs(test) == 1 and v2.subs(c, 0).subs(test) == sp.Rational(1, 13)
    val = sp.Rational(4, 3) * (sp.pi / 2 - 2 * sp.atan(sp.sqrt(sp.Rational(1, 13))))
    return str(val)


if __name__ == "__main__":
    test_star()
    print(
        json.dumps(
            dict(network=test_network(), curve=quartic(), control=conic()), indent=2
        )
    )
