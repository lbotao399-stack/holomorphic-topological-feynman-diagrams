"""Fixed quartics for 52,54 and a second star split for 53."""

import json
from pathlib import Path
from itertools import combinations
import sympy as sp

here = Path(__file__).resolve().parent
L, I, R, t, S, s, x, E, F = sp.symbols("L I R t S s x E F")
P = x + s + R + t
N = S * x - R * t
X = L * x - R * s
Y = I * x - s * t
M = R * I - S * s
A = L * t - S * s
W = L * I * x + S * s**2 - s * (R * I + L * t) + (s + L + I) * N
Z = s * P + Y
B = I * s + I * t + S * s + s * t
dual = [P, W / N, P * M / Y, W / Y, P * A / X, W / X, P * W * s / (X * Y)]


def det(a, b):
    return a.diff(x) * b.subs(x, 0) - a.subs(x, 0) * b.diff(x)


def chart(core):
    if core == 52:
        a, b, c, d, G = P, F - t, dual[6], dual[5], dual[4]
        V = P * Y / (E * M * X)
        J = P + b
        inner = [b * W * B / (M * E), s * (A * J + b * X) / (M * E)]
        scales = [P / X, P * W / X**2]
    else:
        a, b, c, d, G = dual[5], dual[6], F - S, dual[2], dual[4]
        V = P / (E * X)
        J = c * Y + P * M
        inner = [s * (A * J + c * M * X) / E, c * M * W * B / E]
        scales = [P * W / (Y * X**2), P / (Y * X)]
    quartic = [P, W, Z, J]
    U = E * X**2 * (M if core == 52 else Y**2)
    assert sp.factor(V * (a + b) * (c + d) * U - P * W * Z * J) == 0
    raw = [V * a * b * (G * (c + d) + c * d), V * c * d * (G * (a + b) + a * b)]
    for q, h, v in zip(raw, inner, scales):
        assert sp.factor(q - P * h * v**2) == 0
        assert sp.degree(h, x) <= 1
    return quartic


def inverse():
    assert sp.factor(A * Z + s * W - X * B) == 0
    y = W / N - s - L - I
    assert sp.factor(x * y - s**2 - X * Y / N) == 0
    assert (
        sp.factor(L * I * x + R * t * y - s * (R * I + L * t) - S * (x * y - s * s))
        == 0
    )
    # Central conductances reconstructed from the two terminal equations.
    C = sp.Matrix([[x, s], [s, y]])
    a, b, p, q, h, k, c = dual
    for r, l, j in [(R, L, [p, q]), (t, I, [h, k])]:
        v = sp.diag(a, b) * C.inv() * sp.Matrix([r, l])
        assert all(sp.factor(i - z) == 0 for i, z in zip(v, j))
    K = sp.diag(a, b) * C.inv() * sp.diag(a, b)
    assert sp.factor(K[0, 0] - a - p - h - c) == 0
    assert sp.factor(K[1, 1] - b - q - k - c) == 0
    assert sp.factor(K[0, 1] + c) == 0


def controls(k):
    # Physical exterior lengths equal one-based edge indices.
    positions = {52: [6, 5, 9, 2, 4, 8, 1, 3], 54: [5, 1, 2, 9, 8, 3, 6, 4]}
    U, V, r, l, p, q, u, v = positions[k]
    edges = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][k]["edges"]
    strength = {
        tuple(a): sp.Rational(1, j + 1)
        for j, a in enumerate(edges)
        if not (set(a) & {0, 7})
    }
    for c in [u, v]:
        walk = {sum(e) - c: strength.pop(e) for e in list(strength) if c in e}
        for a, b in combinations(sorted(walk), 2):
            strength[a, b] = strength.get((a, b), 0) + walk[a] * walk[b] / sum(
                walk.values()
            )

    def read(i, j):
        return strength[tuple(sorted([i, j]))]

    labels = [(U, r), (V, l), (U, p), (V, p), (U, q), (V, q), (U, V)]
    vals = [read(*ij) for ij in labels]
    assert len(strength) == 9
    B0 = sp.Matrix([[vals[0], 0, vals[2], vals[4]], [0, vals[1], vals[3], vals[5]]])
    K = sp.diag(*[sum(B0[j, :]) for j in range(2)]) + vals[6] * sp.Matrix(
        [[1, -1], [-1, 1]]
    )
    H = B0.T * K.inv() * B0
    data = {
        x: H[0, 0],
        s: H[0, 1],
        R: H[0, 2],
        t: H[0, 3],
        L: H[1, 2],
        I: H[1, 3],
        S: H[2, 3],
        E: read(r, l),
    }
    axis = t if k == 52 else S
    data[F] = data[axis] + (read(r, q) if k == 52 else read(p, q))

    def ev(g):
        return sp.cancel(g.subs(data))

    assert list(map(ev, dual)) == vals and ev(N) != 0
    assert ev(M) > 0 and ev(A) > 0
    quad = chart(k)
    roots = [-j.subs(x, 0) / j.diff(x) for j in quad]
    assert all(ev(j.diff(x)) != 0 for j in quad)
    value = [ev(g) for g in roots]
    assert len(set(value)) == 4
    a, b, c, d = quad
    shape = det(d, a) * det(c, b) / (det(d, b) * det(c, a))
    var = sp.factor(shape.subs({i: j for i, j in data.items() if i != axis}))
    slope = ev(var.diff(axis))
    assert slope != 0
    return dict(
        vertices=positions[k],
        point={str(i): str(j) for i, j in data.items()},
        roots=list(map(str, value)),
        shape=str(ev(var)),
        slope=str(slope),
        axis=str(axis),
    )


def extra():
    a, b, c, d, G, F, H, P, Z, E, r = sp.symbols("a b c d G F H P Z E r")
    total = a + G + P + H
    g = [
        F + H * P / total,
        H * G / total,
        E + H * a / total,
        d + P * G / total,
        P * a / total,
        b + G * a / total,
    ]
    A0, B0, C0, D0, E0, F0 = g
    shape = (B0 * E0 - C0 * D0) / (A0 * F0 - C0 * D0)
    assert (
        sp.factor(
            shape.diff(E) * (A0 * F0 - C0 * D0) ** 2 + D0 * (F * F0 + b * H * P / total)
        )
        == 0
    )
    v = sp.Matrix([Z * (1 + r), Z * (1 + r) / r])
    assert sp.factor(v.jacobian([Z, r]).det() + Z * (1 + r) ** 2 / r**2) == 0
    return 2


if __name__ == "__main__":
    inverse()
    print(
        json.dumps(
            dict(controls={k: controls(k) for k in (52, 54)}, extra=extra()), indent=2
        )
    )
