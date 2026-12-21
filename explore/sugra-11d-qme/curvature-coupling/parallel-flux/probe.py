"""The exact M5 probe bound on equal-radius magnetic products."""

from itertools import combinations, permutations
from math import isqrt

import sympy as s


def pairs():
    return tuple(combinations(range(4), 2))


def complement(F):
    out = {}
    for i, j in pairs():
        k, l = sorted(set(range(4)) - {i, j})
        order = (2 * i, 2 * i + 1, 2 * j, 2 * j + 1, 2 * k, 2 * k + 1, 2 * l, 2 * l + 1)
        assert sum(a > b for a, b in combinations(order, 2)) % 2 == 0
        out[i, j] = F[k, l]
    return out


def planes():
    r, b = s.symbols("r b", positive=True)
    F = dict(zip(pairs(), [r, b, 1, -1, b, r]))
    dual = complement(F)
    assert complement(dual) == F
    shift = (r - 1) / (r + 1)
    changed = [s.cancel((dual[key] - shift * F[key]) * (r + 1)) for key in pairs()]
    assert changed == [2 * r, 2 * b, -2 * r, 2 * r, 2 * b, 2 * r]
    # An oriented graph between the second and fourth sphere tangent spaces.
    V = s.zeros(8, 4)
    V[0, 0] = V[1, 1] = 1
    V[2, 2] = V[3, 3] = 1 / s.sqrt(1 + r)
    V[6, 2] = -s.sqrt(r) / s.sqrt(1 + r)
    V[7, 3] = s.sqrt(r) / s.sqrt(1 + r)
    assert (V.T * V).applyfunc(s.simplify) == s.eye(4)
    area = {
        key: V[[2 * i, 2 * i + 1, 2 * j, 2 * j + 1], :].det()
        for key in pairs()
        for i, j in [key]
    }
    assert s.cancel(sum(F[k] * area[k] for k in pairs())) == 0
    assert s.cancel(sum(dual[k] * area[k] for k in pairs()) - 2 * r / (1 + r)) == 0
    print("shifted coefficients times (1+r) in units sqrt(3)/L", changed)
    print(
        "saturating null plane", [(i + 1, j + 1, v) for (i, j), v in area.items() if v]
    )
    # Reversing a sphere changes all complementary signs together up to
    # orientation. The same minimum is attained with either candidate period.
    for perm in permutations(range(4)):
        P = {k: F[tuple(sorted((perm[k[0]], perm[k[1]])))] for k in F}
        assert all(
            complement(P)[k] == dual[tuple(sorted((perm[k[0]], perm[k[1]])))] for k in F
        )
    # Busemann field for ds^2=dr^2+exp(2r/L)(dx^2+dy^2).
    t, L = s.symbols("t L", positive=True)
    g = s.diag(1, s.exp(2 * t / L), s.exp(2 * t / L))
    assert g.diff(t) / 2 == (g - s.diag(1, 0, 0)) / L
    assert (L * s.sqrt(g.det()) / 2).diff(t) == s.sqrt(g.det())
    # A round wall has tension term 4 pi L^2 sinh(rho)^2,
    # pressure term -4 pi L^3 E integral sinh(rho)^2 d rho.
    z, E = s.symbols("rho E", positive=True)
    action = s.sinh(z) ** 2 - L * E * (s.sinh(2 * z) / 4 - z / 2)
    assert (
        s.trigsimp(action.diff(z) - s.sinh(z) * (2 * s.cosh(z) - L * E * s.sinh(z)))
        == 0
    )
    print("Busemann Hessian and round wall derivative checked")


def periods():
    count = stable = 0
    for p in range(1, 501):
        for m in range(1, p + 1):
            n = isqrt(p * p - m * m)
            if n * n + m * m != p * p or n > m:
                continue
            count += 1
            assert 3 * m * m < (p + m) ** 2
            if 12 * n * n >= p * p:
                assert 12 * m * m <= 11 * p * p
                stable += 1
    print(
        "ordered nonnegative periods m>=n, p<=500",
        count,
        "passing scalar mass bound",
        stable,
    )
    for m, n, p in ((4, 3, 5), (56, 33, 65), (52, 39, 65)):
        assert m * m + n * n == p * p
        print(
            (m, n, p),
            "maximal squared pressure ratio",
            s.Rational(3 * m * m, (p + m) ** 2),
        )


if __name__ == "__main__":
    planes()
    periods()
