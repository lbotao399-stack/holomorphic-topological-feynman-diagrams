"""Independent identity-channel check at the perpendicular fourth-order crossing."""

import hashlib
import json
from math import prod
from pathlib import Path
import runpy
import sympy as sy

ref = runpy.run_path(str(Path(__file__).with_name("2026-12-13-swap-fusion.py")))
K4 = ref["K4"]
x, y, z, s, v, t = R = ref["R"]
G, Q, W, Y, Z, a, J6 = (ref[i] for i in ("G", "Q", "W", "Y", "Z", "a", "J6"))
ctx = ref["ctx"]
names = ref["names"]
T = G.derivative(5)
b = s * Q + y * v
d = (G, Q, Y, T)


def mixed():
    ref["check_paired"]()
    pi = prod(R)
    A, B, C, D, K, H = (pi // j for j in (x, y, t, s, v, z))
    m, n = B + D + K, A + C + K
    det = m * n - K * K
    w = (m * C + K * D, K * C + n * D)
    g = A * w[0] + B * w[1] + H * det
    assert (g * (det * C - C * C * m) - (C * (m * A + K * B)) ** 2) == pi**3 * T * det
    assert H * C * (m * A + K * B) == pi**3 * b
    assert T * Z - b * b == G * Q
    assert T == Q * (s + z + x + v) - (x + v) ** 2
    assert T.derivative(2) == Q
    tr = (s, t, z, x, v, y)
    assert all(f.compose(*tr) == g for f, g in zip((Q, W, Y, T, G, Z, a, b), (W, Q, T, Y, G, Z, b, a)))


def divergence(second=False):
    data = (K4 / ("t-field.json" if second else "identity-field.json")).read_bytes()
    obj = json.loads(data)
    n = 5 if second else 6
    assert "".join(obj["variables"]) == names[:n]
    P = [
        ctx.from_dict({tuple(map(int, k.split())) + (0,) * (6 - n): c for k, c in a.items()})
        for a in obj["terms"]
    ]
    scale = obj["scale"]
    assert len(P) == n and all(sum(m) == 13 - n for p in P for m in p)
    idx = tuple(range(n))
    greedy, excess = ref["greedy"], ref["excess"]
    hs = tuple(f.subs({"t": 0}) for f in d) if second else d
    box = greedy(hs, idx)
    powers = (6, 2, 1, 1)
    swap = (v, y, s, z, x, t)
    assert all(f.compose(*swap) == f for f in hs)
    ft = x**2 * v**2 * (x * s**2 + v * z**2 + 3 * (x + v) * z * s)
    if second:
        margins = [excess(ft, powers, box)]
        cleared = 2 * ft * prod(hs)
    else:
        F = ((J6 // v) * (x + v), 4 * v * z**3 * a * b)
        F = F + tuple(f.compose(*swap) for f in F)
        margins = [excess(f, (6, 2, 3, 1), box) for f in F]
        cleared = sum(F) * G * Q * T
    diff = 0
    parts = []
    face = {}
    traces = {}
    for i, p in enumerate(P):
        dp = p.derivative(i)
        checks = [excess(dp, powers, box)]
        diff += 2 * dp * prod(hs)
        for j, h in enumerate(hs):
            num = p * h.derivative(i)
            if num:
                checks.append(excess(num, [k + 2 * (a == j) for a, k in enumerate(powers)], box))
                diff -= powers[j] * num * prod(f for a, f in enumerate(hs) if a != j)
        mask = ((1 << n) - 1) ^ (1 << i)
        infinity = 2 * (n - 1 + min(ref["weights"](m)[mask] for m in p)) - sum(
            k * val[mask] for k, val in zip(powers, box[1])
        )
        assert min(checks) > 0 and infinity > 0
        parts.append([len(p), checks, infinity])
        e = names[i]
        normal = p.subs({e: 0})
        if normal:
            traces[e] = normal
            order = tuple(j for j in idx if j != i)
            face[e] = excess(normal, powers, greedy([h.subs({e: 0}) for h in hs], order))
    if second:
        assert traces == dict(
            y=scale * 3 * s * v**2 * x * z * (x + v) * (7 * s * x + 11 * s * z - 14 * x * z),
            z=scale * v**2 * x**3 * y * (8 * s**2 - s * v - 15 * s * y - v * y),
        )
    else:
        assert set(traces) == set("xvt")
        assert traces["t"] + traces["t"].compose(*swap) == 2 * scale * ft
        raw = traces["x"] + traces["v"].compose(*swap)
        assert 10 * raw == scale * v**2 * t**2 * (
            90 * s * v * y
            - 18 * s * v * z
            + 90 * s * y**2
            + 90 * v * y**2
            - 371 * v * y * z
            - 78 * v * z**2
            - 45 * z * y**2
        )
    assert diff == scale * cleared
    assert min(face.values()) > 0 and min(margins) > 0
    return dict(
        field_sha256=hashlib.sha256(data).hexdigest(),
        cleared_terms=len(diff),
        bulk_twice_margins=margins,
        components_terms_twice_margins_decay=parts,
        faces_twice_margins=face,
    )


def corner_y():
    # Work directly with simplex slice coordinates, including the numerator.
    a, b, c, d = sy.symbols("a b c d", positive=True)
    X, Z, S, V = 1 / a, 1 / b, 1 / c, 1 / d
    prod0 = a * b * c * d
    assert sy.cancel(prod0 * (X * V * Z + X * V * S + X * S * Z + V * Z * S) - (a + b + c + d)) == 0
    assert sy.cancel((X + Z) * (V + S) * prod0 - (a + b) * (c + d)) == 0
    assert sy.cancel((X + V) * (Z + S) * prod0 - (a + d) * (b + c)) == 0
    top = 3 * S * V**2 * X * Z * (7 * S * X + 11 * S * Z - 14 * X * Z)
    assert sy.cancel(top * prod0**2 - 33 * a - 21 * b + 42 * c) == 0
    u = sy.Symbol("u", positive=True)
    mass = 16 * sy.integrate(sy.sin(u) ** 2 * (sy.pi / 2 - 2 * u), (u, 0, sy.pi / 4))
    return sy.expand(3 * mass)


def corner_z():
    # Gauge y=1. Remove a square root by q = u + sqrt(u^2+w^2−1).
    w, q, u, r, L = sy.symbols("w q u r L", positive=True)
    V = w**2 - 1
    S = (V - u) / (1 + u)
    H = u**2 * (8 * S**2 - S * u - 15 * S - u) / (1 + u)
    F = sy.cancel(H.subs(u, (q - V / q) / 2) / q)
    log1 = (8 * w**4 + 39 * w**2 + 5) / w
    log2 = -(29 * w**2 + 23)
    ratio = (q - w + 1) / (q + w + 1)
    rational = F - log2 / q - log1 * ratio.diff(q) / ratio
    # Every partial fraction left has a rational primitive.
    A = 0
    for term in sy.Add.make_args(sy.apart(rational, q)):
        den = sy.Poly(sy.denom(term), q)
        n = den.degree()
        assert n != 1
        root = 0 if n == 0 else -den.nth(n - 1) / (n * den.nth(n))
        A += term * (q - root) / (1 - n)
    assert sy.cancel(A.diff(q) - rational) == 0
    w0 = (1 + r * r) / (2 * r)
    q1 = (1 - r * r) / (2 * r)
    q2 = q1 / r
    assert sy.cancel((ratio.subs(q, q2) / ratio.subs(q, q1)).subs(w, w0) - 1 / r) == 0
    inner = (A.subs(q, q2) - A.subs(q, q1) - L * (log1 + log2)).subs(w, w0)
    K = sy.cancel(-4 * w0 * w0.diff(r) * inner / (w0**2 - 1) ** 3)
    d = 1 + r
    M = sy.Rational(19, 2) - 64 / d + 168 / d**2 - 208 / d**3 + 104 / d**4
    N = 14 + (24 * r * r - 108 * r - 28) / d**3
    primitive = (M - sy.Rational(27, 2)) * L + N
    dr = lambda p: p.diff(r) + p.diff(L) / r
    assert sy.cancel(dr(primitive) - K) == 0
    U = -r * (19 * r * r + 12 * r + 19) / d**4
    V = 47 / d**2 + 78 / d**3 - 78 / d**4
    assert sy.cancel(-2 * primitive / (1 - r * r) - 27 * L / (1 - r * r) - dr(U * L) - V) == 0
    assert N.subs(r, 1) == 0 and U.subs(r, 0) == 0
    return sy.integrate(V, (r, 0, 1)) - 27 * sy.pi**2 / 8


def matrix(ty, tz):
    pi = sy.pi
    z3 = sy.zeta(3)
    xv = 15 * pi**4 / 16 - 4 * pi**2 - 49 * z3 / 4 - sy.Rational(81, 2)
    t0 = -ty - tz
    gap = sy.expand(-(xv + t0) / 6)
    A, B, C, D, J, L, N = sy.symbols("A B C D J L N")
    E = -(
        sy.Matrix([[1, -1, -1]]) * sy.Matrix([[A, B, C], [B, D, B], [C, B, A]]) * sy.Matrix([1, 1, -1])
    )[0]
    assert E == -2 * A + 2 * C + D
    known = {
        L: gap - 16 * pi**2 * E / 3,
        J: 32 * pi**2 * A / 3 + 5 * pi**4 / 48 + 7 * z3 / 12 - 23 * pi**2 / 72 - sy.Rational(15, 2),
    }
    d0 = 1 / (4 * pi**2) - sy.Rational(1, 48) - 2 * A - 4 * B - 2 * C
    data = json.loads((K4.parent / "assembly.json").read_bytes())
    sym = {str(t): t for t in (A, B, C, D, J, L, N)}
    # Reassemble from both columns of each graph sector before simplification.
    raw = [
        sum(sy.sympify(row[j], locals=sym) for row in data["perpendicular"].values()) for j in range(2)
    ]
    result = [sy.expand(r.subs(known).subs(D, d0)) for r in raw]
    target = [
        sy.expand(sy.sympify(h, locals=sym).subs(sy.Symbol("x"), sy.Rational(1, 2)))
        for h in data["comparison"]
    ]
    assert result == target
    return dict(
        ty=str(ty),
        tz=str(tz),
        t=str(t0),
        x_plus_v=str(xv),
        L_plus_16pi2E_over3=str(gap),
        matrix=list(map(str, result)),
    )


if __name__ == "__main__":
    mixed()
    print(
        json.dumps(
            dict(six=divergence(), five=divergence(True), values=matrix(corner_y(), corner_z())),
            indent=2,
        )
    )
