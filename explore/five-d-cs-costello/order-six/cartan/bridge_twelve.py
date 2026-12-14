"""Pole positions and individual quadratic characters on the bridged core."""

import json
from collections import Counter
import sympy as S

a, H, G, v, w, z, p = S.symbols("a H G v w z p")
T = H * (G + 1) + G
D1 = (v + w) * z + v * w
D2 = (G + 1 - v - w) * (H - z) + (G - v) * (1 - w)
Q = (H - z) * D1 + z * D2
Delta = (H - z) * D1 - z * D2
P = z / D1
U = (H - z) / D2
Z = z * (H - z) / Q
limits = [H / T, (H + 1) / T, (H - 1) / T, (H + G) / T, 1 / (G + 1)]
shapes = [a * z * (H - z), a * D1 * D2, D1 * (H - z + a * D2), D2 * (z + a * D1)]
inner = [1, H + a * T, H + 1 + a * T, H - 1 + a * T, H + G + a * T]


def sites():
    small = [z, H - z, D1, D2]
    for c in limits:
        small.extend([z - c * D1, H - z - c * D2])
    assert S.cancel(T * z * (H - z) - H * Q + (G * z - H * v) * (z - H * w)) == 0
    small.extend((G * z - H * v, z - H * w))
    extra = [Q, Delta] + [z * (H - z) - c * Q for c in limits[1:]]
    quad = []
    for E in extra:
        assert S.degree(E, w) == 1
        if S.degree(S.cancel(E), z) == 1:
            small.append(E)
        else:
            assert S.degree(E, z) == 2
            quad.append(E)
    assert len(quad) == 5
    for E in small:
        assert S.degree(E, w) <= 1 and S.degree(S.cancel(E), z) == 1
    return small, quad


def classes():
    # Check all distinct nonconstant substitutions after the pendant integration.
    out = [z * (H - z), D1 * D2, (H - z) * D1, z * D2, Q]
    for c in limits:
        out.extend(
            [
                D1 * (H - z - c * D2),
                D2 * (z - c * D1),
                (H - z) * (z - c * D1),
                z * (H - z - c * D2),
                z * (H - z) - c * Q,
            ]
        )
    for E in out:
        assert S.degree(S.cancel(E), z) <= 2 and S.degree(E, w) <= 2
    for c in limits:
        assert (
            S.cancel(P * z * (H - z) * (P - c) * D1**2 - z**2 * (H - z) * (z - c * D1))
            == 0
        )
        assert (
            S.cancel(
                U * z * (H - z) * (U - c) * D2**2 - (H - z) ** 2 * z * (H - z - c * D2)
            )
            == 0
        )
        assert (
            S.cancel(
                Z * z * (H - z) * (Z - c) * Q**2
                - z**2 * (H - z) ** 2 * (z * (H - z) - c * Q)
            )
            == 0
        )
    for s0 in shapes:
        for t in inner:
            p = S.Poly(s0 * t, a)
            assert p.degree() <= 2
            assert p.degree() >= 1
    return out


def factors(q):
    n, d = S.cancel(q).as_numer_denom()
    if not n:
        return None
    return frozenset(
        t for f in (n, d) for t, j in S.factor_list(f)[1] if j % 2 and t.has(p)
    )


def example(point):
    # For the degree control enumerate products via XOR of square-free factors.
    c = [S.cancel(t.subs(point)) for t in classes()]
    low, hi = sites()
    low = [S.cancel(t.subs(point)) for t in low]
    hi = [S.cancel(t.subs(point)) for t in hi]
    delta = [S.discriminant(t, z) for t in hi]
    assert all(S.degree(t, w) <= 2 for t in delta)
    counts = Counter()
    high = []
    for eq in [None] + low + hi:
        if eq is None:
            sub = {w: p}
            base = [S.Poly(q, z).LC().subs(sub) for q in c]
        elif eq in hi:
            W = S.cancel(-eq.subs(w, 0) / eq.diff(w))
            assert S.degree(W.as_numer_denom()[0], z) <= 2
            assert S.cancel(eq.subs(w, W)) == 0
            assert (
                S.cancel(eq.diff(z).subs(w, W) ** 2 - S.discriminant(eq, z).subs(w, W))
                == 0
            )
            sub = {w: W.subs(z, p)}
            base = [q.subs(z, p).subs(sub) for q in c]
        else:
            site = S.cancel(-eq.subs(z, 0) / eq.diff(z))
            sub = {w: p}
            base = [q.subs(z, site).subs(sub) for q in c]
        charts = [frozenset()]
        for r, d in zip(hi, delta):
            if eq == r:
                continue
            mask = factors(d.subs(sub))
            charts.extend([row ^ mask for row in charts])
        here = Counter()
        for t in base:
            q = factors(t)
            if q is None:
                continue
            for s in charts:
                deg = sum(int(f.as_poly(p).degree()) for f in q ^ s)
                here[deg] += 1
        high.append(max(here))
        counts.update(here)
    assert max(counts) <= 22
    return dict(
        point={str(k): str(x) for k, x in point.items()},
        upper=high,
        degree=dict(sorted(counts.items())),
    )


def control():
    X = G / T
    Y = H / T + a
    assert S.cancel(X * Y + (X + Y) / T - (1 + (G + 1) * a) / T) == 0
    assert S.cancel((1 + G) * Z - (1 + G) * P * U / (P + U)) == 0

    def beta(r, t):
        return S.gamma(r) * S.gamma(t) / S.gamma(r + t)

    h = S.Rational(1, 2)
    bare = S.Rational(4, 25) * S.pi / 15
    after = bare * beta(3 * h, h) * beta(7 * h, 7 * h)
    full = after * beta(7, 1) * beta(2, 1)
    assert after == S.pi**3 / 38400 and full == S.pi**3 / 537600
    return dict(after=str(after), full=str(full))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                classes=len(classes()),
                sites=list(map(len, sites())),
                test=example({G: 2, H: 5, v: S.Rational(2, 7)}),
                control=control(),
            ),
            indent=2,
        )
    )
