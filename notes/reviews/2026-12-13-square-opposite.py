"""Independent reversed moments, Jacobians and two-pole integration on graph 4."""

from pathlib import Path
from math import comb, prod
from functools import lru_cache
from flint import fmpq as Q, fmpq_mat as M, fmpq_poly as P
import json, sys

BASE = (
    Path(__file__).resolve().parents[2] / "explore/line-defects/4d-cs-crossing/chambers"
)
sys.path.insert(0, str(BASE))
import resistance

x = P([0, 1])


def linear(polys, target, n):
    A = M([[z[k] for k in range(n)] for z in polys])
    v = (M([[target[k] for k in range(n)]]) * A.inv()).entries()
    assert sum((z * a for z, a in zip(polys, v)), P([])) == target
    return v


@lru_cache(None)
def moment(i, j, D, k):
    # First integrate c, then write z=D sqrt(1+k d). Use derivatives of
    # z^{1-2n}, z/(1+z^2)^n and arctan(z), over the common denominator.
    polys = [(1 - 2 * n) * x ** (2 - n) * (1 + x) ** 3 for n in (1, 2)]
    polys.extend(x**2 * (1 + (1 - 2 * n) * x) * (1 + x) ** (2 - n) for n in (1, 2))
    polys.append(x**2 * (1 + x) ** 2)
    target = sum(
        (
            (-1) ** (j - h)
            * comb(j, h)
            * D ** (3 - 2 * (i + h))
            * x ** (i + h)
            * (1 + x) ** (2 - i)
            for h in range(j + 1)
        ),
        P([]),
    )
    a, b, c, d, e = linear(polys, target, 5)
    factor = 2 * [Q(2, 5), Q(4, 15), Q(16, 15)][i] * k ** (i - j)
    return (
        factor * (-a / D - b / D**3 - c * D / (1 + D**2) - d * D / (1 + D**2) ** 2),
        factor * e,
    )


@lru_cache(None)
def split(a, b, m, n, e, f, g, h):
    R = e * f + (e + f) * x
    S = g * h + (g + h) * (1 - x)
    den = R ** max(m, 0) * S ** max(n, 0)
    num = x**a * (1 - x) ** b * R ** max(-m, 0) * S ** max(-n, 0)
    H, z = divmod(num, den)
    u = sum(c / Q(j + 1) for j, c in enumerate(H))
    pieces = []
    for T, d in [(R, m), (S, n)]:
        for j in range(1, d + 1):
            pieces.append((T, j))
    if not pieces:
        assert not z
        return u, Q(0), Q(0), Q(0), Q(0)
    weights = linear([den // T**j for T, j in pieces], z, len(pieces))
    cols = [Q(0)] * 4
    for (T, j), w in zip(pieces, weights):
        offset = 0 if T == R else 2
        l, r = sorted([T(0), T(1)])
        scale = w / (r - l)
        if j == 1:
            cols[offset + 1] += scale
        else:
            cols[offset] += scale * (l ** (1 - j) - r ** (1 - j)) / (j - 1)
    return (u, *cols)


def grouped(terms, D, k, e, f, g, h):
    sums = [[Q(0)] * 5 for _ in range(2)]
    for (a, b, i, j, r, s, t, u), c in terms:
        v = split(a, b, a + r + s - 2, b + t + u - 2, e, f, g, h)
        for row, A in zip(sums, moment(i, j, D, k)):
            L = A * c * e**r * f**s * g**t * h**u
            for n, z in enumerate(v):
                row[n] += L * z
    return sums


def jac(v):
    a, b, c = v
    r = a * b + b * c + a * c
    T = M(
        [
            [(int(i == j) * r - v[i] * (a + b + c - v[j])) / r**2 for j in range(3)]
            for i in range(3)
        ]
    )
    assert T.det() == -1 / r**3
    return r


def run():
    data = json.loads((BASE / "square-opposite/check.json").read_bytes())
    key, X, H, Y, (B, W), rows = list(resistance.cores())[4]
    assert B is None and W[1] == 7
    terms = [(list(map(int, E)), int(c) // 192) for E, c in W[0].terms()]
    assert len(terms) == 823
    checks = []
    for rec in data["examples"]:
        D, u, v, y = map(Q, rec["point"])
        k = 1 + D**2 * (1 - u)
        Z = k - 1
        T = (1 + D**2 - k) / k
        e, f = Z * y, T * y * v
        g, h = Z - e, T - f
        J = (e + f) * (g + h + g * h) + (g + h) * e * f
        for A in [Q(2, 7), Q(1, 6)]:
            R = jac([A, e, f])
            S = jac([1 - A, g, h])
            c, d = Q(3, 2), Q(7, 5)
            vals = A / R, (1 - A) / S, c, d, e / R, f / R, g / S, h / S

            def at(F):
                return sum(
                    int(z) * prod(w ** int(n) for n, w in zip(I, vals))
                    for I, z in F.terms()
                )

            assert at(X) * R * S == J and at(H) * R * S == D**2
            assert at(Y) * R * S == 1 + c * (1 + T) + d * k + c * d * D**2
        primary = grouped(terms, D, k, e, f, g, h)
        other = grouped(terms, D, k, g, h, e, f)
        swap = grouped(terms, D, 1 + T, f, e, h, g)
        assert primary == swap
        out = []
        for A, B0 in zip(primary, other):
            assert A == B0[:1] + B0[3:] + B0[1:3]
            out.extend([A[0] + A[1] + B0[3], A[2] + B0[4]])
        result = [str(z * D**2 * Z * T * y / (3072 * k * J)) for z in out]
        assert result == rec["kernel"]
        delta = T / Z
        assert delta == u / (k * (1 - u))
        assert 1 + delta / (1 + T) == D**2 / (Z * (1 + T))
        assert delta - delta / (1 + T) == T**2 / (Z * (1 + T))
        checks.append(dict(point=rec["point"], kernel=result, offset=str(delta)))
    return dict(
        terms=len(terms),
        moments=moment.cache_info().currsize,
        divisions=split.cache_info().currsize,
        checks=checks,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
