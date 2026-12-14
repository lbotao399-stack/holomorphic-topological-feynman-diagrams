"""Spanning trees of the terminal networks and checks on both paths."""

from itertools import combinations
from math import prod
import json
import sympy as h


def trees(n, E, R):
    fields = [0] * len(E)
    total = 0
    number = [0] * len(E)
    count = 0
    for selected in combinations(range(len(E)), n - 1):
        # Terminal n-2 is the source, n-1 the sink.
        con = [[] for _ in range(n)]
        for i in selected:
            a, b = E[i]
            con[a].append((b, i))
            con[b].append((a, i))
        stack = [n - 2]
        used = {n - 2: []}
        for a in stack:
            for b, i in con[a]:
                if b not in used:
                    stack.append(b)
                    used[b] = used[a] + [i]
        if len(stack) < n:
            continue
        count += 1
        mon = prod(v for i, v in enumerate(R) if i not in selected)
        total += mon
        for i in used[n - 1]:
            fields[i] += mon
            number[i] += 1
    return total, fields, [count, number]


def circuits():
    x, y, z, s, v, t, d, e = h.symbols("x y z s v t d e")
    Q = x + y + v
    W = s + t + v
    Y = W * (x + z + t) - t * t
    Z = Q * W - v * v
    a = x * W + t * v
    b = t * Q + v * x
    G = h.cancel((Y * Z - a * a) / W)
    E = [(3, 0), (3, 1), (3, 2), (1, 4), (2, 4), (0, 1), (0, 2)]
    total, paths, j = trees(5, E, [t, s, z, d, e, v, x])
    b1 = v * (t + z + x) + t * x
    H = [
        e * s * x + d * v * z + s * z * (v + x + y),
        e * b1 + z * b,
        d * a + s * b,
        e * Y + z * a,
        d * Y + s * b1,
        G,
    ]
    for actual, expect in zip(paths[:5] + [total], H):
        assert not h.expand(actual - expect.subs(y, d + e))
    total, paths, k = trees(
        4, [(2, 0), (2, 1), (0, 3), (1, 3), (0, 1), (2, 3)], [x, y, t, s, v, z]
    )
    for actual, expect in zip(
        paths[:4] + [paths[5], total],
        [z * (Z - a), z * a, z * (Z - b), z * b, G - z * Z, G],
    ):
        assert not h.expand(actual - expect)
    return dict(path=j, mixed=k)


def chart():
    # Compute dp dq dr / dx dt dv at the original point, after
    # removing the three scalar square-root denominators.
    x, t, v = h.symbols("x t v")
    A = x + t * (1 - t)
    B = x + v * (1 - v)
    y = x + t * v
    J = h.Matrix(
        [
            [-t, 2 * A - t * (1 - 2 * t), 0],
            [-v, 0, 2 * B - v * (1 - 2 * v)],
            [
                2 * A * B - y * (A + B),
                2 * v * A * B - y * B * (1 - 2 * t),
                2 * t * A * B - y * A * (1 - 2 * v),
            ],
        ]
    )
    D = A * B - y * y + t * t * B + v * v * A + 2 * t * v * y
    assert not h.factor(J.det() - 2 * D * A * B)
    assert not h.factor(D * (1 - t - v) - A * B + y * y)
    return str(h.factor(J.det()))


def roots():
    i = h.I
    w = h.symbols("w")
    m = (1 - w) / (1 + w)
    a = [0, 1, -1] + [sg * i * x for sg in (1, -1) for x in (1, w, 1 / w, m, 1 / m)]
    b = [0, 1, -1] + [sg * x for sg in (1, -1) for x in (w, 1 / w)]
    out = []
    for letters, n in [(a, 8), (b, 4)]:
        B = h.Poly((1 + w * w) * ((1 + i * w) ** n - (1 - i * w) ** n), w, extension=i)
        product = h.Poly(1, w, extension=i)
        for p, q in combinations(letters, 2):
            for m in h.cancel(p - q).as_numer_denom():
                product = h.lcm(product, h.Poly(m, w, extension=i).sqf_part())
        assert B.rem(product).is_zero
        out.append(str(product.monic().as_expr()))
    return out


print(json.dumps(dict(trees=circuits(), forward=chart(), poles=roots()), indent=1))
