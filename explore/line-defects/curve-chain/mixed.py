"""Direct mixed-direction check using the two endpoint paths and the real covariance."""

from itertools import product, combinations
from math import factorial, prod
from fractions import Fraction
from flint import fmpz_mat, fmpz_mpoly_ctx
import json


def certificate(d):
    # Vertex order X,Y,V,(W), A,B. The first and last edges are tails.
    n, E = 4 - d, 6 - d
    X, Y, V, W = 0, 1, 2, (n + 1 if d else 3)
    A, B = n, n + 1
    edges = [(A, V), (V, X), (X, W), (V, Y), (Y, W)] + ([] if d else [(W, B)])
    t = list(fmpz_mpoly_ctx.get([f"t{i}" for i in range(E)]).gens())
    a, b, r = t[1] + t[2], t[3] + t[4], (t[0] if d else t[0] + t[5])
    U = a * b + r * (a + b)
    routes = [[int(i not in (3, 4)), int(i not in (1, 2))] for i in range(E)]

    def adj(v):
        p, q = v
        return [(r + b) * p - r * q, (r + a) * q - r * p]

    def dot(u, v):
        return sum(i * j for i, j in zip(u, v))

    I = [dot(u, adj((1, 1))) for u in routes]
    assert I[3] == a

    def current(path):
        g = adj([sum(t[i] * routes[i][j] for i in path) for j in (0, 1)])
        return [int(i in path) * U - dot(u, g) for i, u in enumerate(routes)]

    Jx = current([0, 1])
    Jy = current([0, 3])
    Jw = current([0, 1, 2])
    # All J and I numerators above have one U cleared.
    # Twice the real off-diagonal covariance, multiplied by U.
    Z = {(i, j): -dot(routes[i], adj(routes[j])) for i, j in combinations(range(E), 2)}
    incidence = []
    for u, v in edges:
        for j in range(3):
            incidence.append(
                [
                    int(j == k) * (int(v == s) - int(u == s))
                    for s in range(n)
                    for k in range(3)
                ]
                + ([int(j == 1) * int(v == B)] if d else [])
            )
    zero = linear = hits = 0
    for f in product(range(3), repeat=E):
        T, M, R = [[i for i, z in enumerate(f) if z == j] for j in range(3)]
        if len(T) != 2 or len(R) != 2:
            continue
        omit = [3 * i + z for i, z in enumerate(f)]
        signed = fmpz_mat(
            [x for i, x in enumerate(incidence) if i not in omit]
        ).det() * (-1) ** ((sum(omit) + E * (E - 1) // 2) % 2)
        if not signed:
            continue
        hits += 1
        normal = Jy[M[0]] if d else Jy[M[0]] * Jw[M[1]] + Jw[M[0]] * Jy[M[1]]
        fixed = int(signed) * Z[tuple(R)] * normal
        p, q = T
        zero += fixed * I[p] * I[q]
        linear += fixed * (Jx[p] * I[q] + I[p] * Jx[q])
    # The coefficient with no X derivative vanishes before adding external
    # derivatives. Each tangent derivative at edge 3 therefore supplies -a/U.
    assert zero == 0 and linear == (2 * d - 1) * U ** (E - 2)
    return dict(
        complementary_minors=hits,
        denominator_terms=len(U),
        cleared_terms=len(linear),
        sign=2 * d - 1,
    )


def moments():
    values = []
    for k in range(19):
        # B(3/2,3/2+k)/pi, by explicit lower-half Gamma factorials
        C = Fraction(
            factorial(2 * k + 2), 2 * 4 ** (k + 1) * factorial(k + 1) * factorial(k + 2)
        )
        # Independent x=sin^2 theta and expand cos^2=1-sin^2.
        D = Fraction(
            factorial(2 * k + 2), 4 ** (k + 1) * factorial(k + 1) ** 2
        ) - Fraction(factorial(2 * k + 4), 4 ** (k + 2) * factorial(k + 2) ** 2)
        assert C == D
        e = (-1) ** k
        values.append(
            [str(e * factorial(k + 1) * C / 4), str(-e * factorial(k) * C / 6)]
        )
    assert values[0] == ["1/32", "-1/48"]
    return values


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                one_tail=certificate(1),
                two_tails=certificate(0),
                units_pi_minus_four=moments(),
            ),
            indent=2,
            sort_keys=True,
        )
    )
