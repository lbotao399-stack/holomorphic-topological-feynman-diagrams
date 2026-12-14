"""Exact class count on core 62 at fixed hyperbola products, and a positive integral."""

from collections import Counter
import json
from itertools import product
import sympy as S

X, H, K, R, z = S.symbols("X H K R z", positive=True)
x = X - 1
y = H / X - 1
r = R * X - 1
t = K / (R * X) - 1
G = S.Matrix([x, y, 1])
A = S.Matrix([r, t, 1])


def D(V):
    a, b, c = V
    return a * b + b * c + c * a


def parts(p):
    n, d = S.cancel(p).as_numer_denom()
    assert n and d
    return frozenset(f for f, k in S.factor_list(n * d)[1] if f.has(X) and k % 2)


def cls(row):
    return sorted(str(S.prod(sorted(t, key=str))) for t in row)


def geometry():
    L = H * R + K / R - 2
    assert S.cancel(D(G - z * A) - (H - 1) + z * L - z**2 * (K - 1)) == 0
    assert (
        S.cancel(
            G.col_join(A).extract([0, 1, 3, 4], [0]).jacobian([X, H, R, K]).det()
            - 1 / (R * X)
        )
        == 0
    )
    assert (
        S.cancel(
            S.Matrix([x, y, z * r, z * t, z]).jacobian([X, H, R, K, z]).det()
            - z**2 / (X * R)
        )
        == 0
    )
    endpoints = [x / r, y / t, S.S.One]
    # The cubic is simple except for the proportional ray.
    assert S.cancel((L**2 - 4 * (H - 1) * (K - 1)).subs({R: 1, K: H})) == 0
    outer = {parts(p) for p in [r * t, r, t, 1, r + 1, t + 1, r + t]}
    inner = {parts(p) for p in [1, x, x - 1, x + 1, y, y - 1, y + 1, x * y, x + y]}
    rad = {parts(p * D(G - p * A)) for p in endpoints} | {frozenset()}
    values = {a ^ b ^ c for a, b, c in product(outer, inner, rad)}
    counts = Counter(sum(int(S.degree(f, X)) for f in row) for row in values)
    assert max(counts) <= 8
    return dict(
        first=cls(inner),
        box=cls(outer),
        split=cls(rad),
        degree=dict(sorted(counts.items())),
    )


def control():
    # Positive sector x>r and y>t. Integrate the radial derivative exactly.
    d = S.factor(D(G - z * A))
    assert S.cancel((D(G) - z**2 * D(A)) - (d - z * d.diff(z))) == 0
    assert S.cancel(d.subs(z, 1) - (1 - R) * (H - K / R)) == 0
    chain = S.cancel(
        (r * t) ** 5 / X**3 * (R**2 * X**3 / (r * t) ** 2) ** 2 / (R * X) ** 2
    )
    assert S.cancel(chain - R * (R * X - 1) * (K - R * X)) == 0
    # Normalize the first response at its actual scale.
    b = S.Matrix([x, y, 1]) / (H - 1)
    assert S.cancel(D(b) - 1 / (H - 1)) == 0
    assert S.cancel(b[0] + b[2] - X / (H - 1)) == 0
    half = S.Rational(1, 2)

    def beta(a, b):
        return S.gamma(a) * S.gamma(b) / S.gamma(a + b)

    box = S.Rational(2, 5) ** 3
    Xfactor = beta(3 * half, 3 * half)
    Rfactor = beta(half, half)
    last = beta(half, 2)
    result = S.simplify(box * S.pi / 15 * Xfactor * Rfactor * last)
    assert result == 4 * S.pi**3 / 5625
    return dict(
        box=str(box), X=str(Xfactor), R=str(Rfactor), last=str(last), value=str(result)
    )


if __name__ == "__main__":
    print(json.dumps(dict(geometry=geometry(), control=control()), indent=2))
