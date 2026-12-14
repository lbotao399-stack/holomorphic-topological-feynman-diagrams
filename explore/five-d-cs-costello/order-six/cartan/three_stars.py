"""Core 51 triple-star determinants, endpoint ideals and normalized transport."""

from pathlib import Path
import json
import sympy as sp

here = Path(__file__).resolve().parent
x, y, z, d, f, g = sp.symbols("x y z d f g")
L = (1 - x) * (1 - z) - f
A = x * y - d
B = z * (1 - y) - g
X = x * z - d * z - g * x
p = d * z / (z - g)
G = (1 - z - f) * (z - g) - d * z * (1 - z)


def D(t):
    a, b, c = t
    return a * b + b * c + a * c


def network():
    row = json.loads((here / "fiber.json").read_text())["cores"]["51"]
    edges = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][51]["edges"]
    T = {
        tuple(e): sp.Integer(i + 1)
        for i, e in enumerate(edges)
        if not set(e) & set(row["triangle"])
    }
    assert len(T) == 9
    a, e = {}, {}
    for k, i, j in [(0, 1, 2), (1, 0, 2), (2, 0, 1)]:
        u, v, w = (T[k, l] for l in (6 + i, 6 + j, 9))
        h = D([u, v, w])
        a[i, j], a[j, i] = v / h, u / h
        e[i, j] = e[j, i] = w / h
        assert D([v / h, u / h, w / h]) == 1 / h
    t = [sum(a[i, j] for j in range(3) if i != j) for i in range(3)]
    b = [t[i] + sum(e[i, j] for j in range(3) if i != j) for i in range(3)]

    def split(i, j):
        return (a[i, j] + e[i, j]) / b[i]

    values = {x: split(1, 0), y: split(0, 1), z: split(2, 0)}
    pairs = [(0, 1), (1, 2), (0, 2)]
    total = [e[i, j] + t[i] * t[j] / sum(t) for i, j in pairs]
    values.update(
        {var: e[i, j] ** 2 / (b[i] * b[j]) for var, (i, j) in zip((d, f, g), pairs)}
    )
    denom = 1
    for (i, j), pol in zip(pairs, (A, L, B)):
        v = D([a[i, j], a[j, i], e[i, j]])
        assert v == b[i] * b[j] * pol.subs(values) > 0
        denom *= v
    arms = [total[i] / D(total) for i in [1, 2, 0]]
    assert arms == list(map(sp.Rational, row["metric"]))
    cycle = sum(t) * D(total) / denom
    assert cycle == sp.Integer(row["determinant"])
    assert 0 < p.subs(values) < values[x] < 1
    return dict(
        t=list(map(str, t)),
        terminal=list(map(str, total)),
        split={str(k): str(v) for k, v in values.items()},
        response=list(map(str, arms)),
        cycle=int(cycle),
    )


def conic():
    v = sp.Symbol("v")
    Y = (d / x + (1 - g / z) * v * v) / (1 + v * v)
    assert sp.factor((z * A / (x * B)).subs(y, Y) - v * v) == 0
    assert (
        sp.factor(Y.diff(v) ** 2 * x * z * (1 + v * v) ** 2 / (4 * A * B).subs(y, Y))
        == 1
    )
    A0 = X * v * v / (z * (1 + v * v))
    B0 = X / (x * (1 + v * v))
    assert sp.cancel(A.subs(y, Y) - A0) == sp.cancel(B.subs(y, Y) - B0) == 0
    C0 = A * B * L
    C1 = x * z * L
    count = 0
    for n in (x, y, z, d, f, g):
        # d theta = sqrt(C1/C0) times the following rational function.
        h = (
            A
            * (sp.diff(z * A, n) / (z * A) - sp.diff(x * B, n) / (x * B))
            / (2 * X)
            * B
        )
        assert sp.cancel(h - A * B * sp.diff(sp.log(z * A / (x * B)), n) / (2 * X)) == 0
        w = sp.diff(z * A / (x * B), n)
        assert (
            sp.cancel(
                h * h * C1 / C0
                - w * w / ((4 * z * A / (x * B)) * (1 + z * A / (x * B)) ** 2)
            )
            == 0
        )
        count += 1
    assert sp.cancel(C0.subs(x, 0) + d * B * (1 - z - f)) == 0
    assert sp.cancel(C0.subs(x, p) + d * G * B**2 / (z - g) ** 2) == 0
    assert sp.cancel(C1.subs(x, p) - d * G * z**2 / (z - g) ** 2) == 0
    assert sp.expand(C0).coeff(x, 2) == sp.expand(-y * B * (1 - z))
    assert sp.expand(C1).coeff(x, 2) == sp.expand(-z * (1 - z))
    return dict(
        derivatives=count,
        zero=str(sp.factor(C0.subs(x, 0))),
        moving=str(G),
        infinity=[
            str(sp.factor(Q.coeff(x, 2))) for Q in (sp.expand(C0), sp.expand(C1))
        ],
    )


def motion():
    r, s, t, u, v, w, h, hp, m, n = sp.symbols("r s t u v w h hp m n")
    V = m + n * x + w * x**2
    Vr = V.subs(x, r)
    Vs = V.subs(x, s)
    Vt = V.subs(x, t)
    # Logarithmic derivative of normalized h at pole t with two moving branch points.
    val = (
        (Vt - Vr) / (t - r)
        + (Vt - Vs) / (t - s)
        - (V - Vr) / (x - r)
        - (V - Vs) / (x - s)
        - 2 * (V - Vt) / (x - t)
        + 2 * V.diff(x)
    )
    assert sp.cancel(val) == 0
    assert (
        sp.cancel(
            (
                val - (Vt - Vr) / (t - r) - (Vt - Vs) / (t - s) + 2 * (V - Vt) / (x - t)
            ).subs(w, 0)
        )
        == 0
    )
    assert sp.cancel((val - (Vt - Vs) / (t - s) + (V - Vs) / (x - s)).subs(w, 0)) == 0
    return 3


if __name__ == "__main__":
    print(json.dumps(dict(network=network(), conic=conic(), motion=motion()), indent=2))
