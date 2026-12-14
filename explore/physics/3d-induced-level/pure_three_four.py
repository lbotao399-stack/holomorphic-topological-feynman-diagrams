"""Double-curl residue tests on the fourth page of the relative complex."""

from collections import defaultdict
from fractions import Fraction
import json
import sympy as s
from pure_bound import D


def moments():
    weights = defaultdict(Fraction)
    for ds in [(2, 0, 0), (0, 2, 0), (0, 0, 2)]:
        for r, k, v in D["fan"](*ds):
            weights[r, k] += v
    assert dict(weights) == {
        (3, 1): Fraction(1, 5),
        (1, 3): Fraction(1, 5),
        (2, 2): Fraction(1, 6),
    }
    order = (2, 1, 4, 3, 6, 5, 8, 7, 9, 0)
    inversions = sum(i > j for h, i in enumerate(order) for j in order[h + 1 :])
    assert inversions == 13
    return dict(
        path2={str(k): str(v) for k, v in weights.items()}, path4_inversions=inversions
    )


def residues():
    b, l, r, m, n, A, E, z, u = s.symbols("b l r m n A E z u")
    q = (1, b)
    lam = (l, r)
    mu = (m, n)
    F = (A, E)
    K = (b * b * A / 6, E / 6)

    def curl(i, d, t):
        j = 1 - i
        return (
            (-1 if i == 0 else 1)
            * sum(
                s.binomial(d, k) * [0, lam[j], mu[j], 0][k] * t ** (d - k)
                for k in range(1, d + 1)
            )
            / q[i]
        )

    # Terms independent of the marked variable cancel on antisymmetrizing.
    raw = 0
    for i in range(2):
        for j in range(2):
            mark = curl(i, 1, u)
            raw -= q[j] ** 5 * mu[j] * curl(j, 2, z) * mark * F[i] / 180
            raw += (
                q[j] ** 3
                * (lam[j] * curl(j, 3, z) / 5 + mu[j] * curl(j, 2, z) / 6)
                * mark
                * K[i]
            )
            # Additional pole: differentiate in exactly one scalar constant.
            raw -= (
                q[j] ** 3
                * lam[j]
                * K[i]
                / 3
                * (curl(j, 2, 0) * z * mark + curl(j, 1, z) * curl(i, 2, 0) * u)
            )
    result = s.expand(raw - raw.xreplace({z: u, u: z}))
    linear = result.coeff(z, 1)
    C = -r * A + l * E / b
    tests = [
        (l, (b * b - 1) * (4 * b * b - 1) * m * r * C / 90),
        (r, -(b * b - 1) * (b * b - 4) * n * l * C / 90),
    ]
    for v, T in tests:
        assert s.expand((linear - T).subs(v, 0)) == 0
    return [str(s.factor(linear.subs(v, 0))) for v, _ in tests]


def gauge():
    b, x, p, w, q = s.symbols("b x p w q")
    X, Y = [2, x], [2, w]
    for i in range(2, 5):
        X.append(s.expand(x * X[-1] - p * X[-2]))
        Y.append(s.expand(w * Y[-1] - q * Y[-2]))
    h = [X[j] + b * Y[j] for j in range(1, 5)]
    eliminate = {x: -b * w, p: b * (b + 1) * w**2 / 2 - b * q}
    assert all(s.expand(v.subs(eliminate)) == 0 for v in h[:2])
    assert (
        s.expand((h[3] + (b - 1) * w * h[2] + 2 * (1 + b) * p * q).subs(eliminate)) == 0
    )
    pair = [
        s.factor(v.subs(eliminate).subs(q, (b + 2) * w**2 / 6)) for v in [p * w, q * w]
    ]
    assert s.expand(pair[0] - b * (2 * b + 1) * w**3 / 6) == 0
    assert s.expand(pair[1] - (b + 2) * w**3 / 6) == 0
    return list(map(str, pair))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(moments=moments(), residues=residues(), degree_three=gauge()), indent=2
        )
    )
