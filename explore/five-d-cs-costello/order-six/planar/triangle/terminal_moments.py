"""All polynomial moments on the terminal octahedron. Exact half checks."""

import json
from math import prod
from itertools import combinations_with_replacement
from flint import fmpz_mpoly_ctx as Poly
import terminal31 as chart
from terminal31 import Q, Pol, L, T


def angular(P, a, b, power):
    """Integrate phi=2 asin sqrt(r) against r^a (1-r)^(-b) log^power(r)/pi."""
    x = L
    if a == -1:
        assert not power
        P = (P - P(0) * (1 - x) ** (b - 1)) // x
    else:
        assert a >= 0
        P = P * x**a
    if not P:
        return Pol([])
    assert P.degree() <= b - 2
    result = Pol([])
    for j, c in enumerate(P(1 - x)):
        if not c:
            continue
        assert b - j >= 2
        if power:
            n = b - j - 1
            # primitive ((1-r)^(-n)-1)/n, endpoint term in log(1-delta)
            result += c * (chart.unit(-Q(1, n**2)) - chart.Beta(1, 1 - 2 * n)[1] / n)
    return result


def residue(P, a, b, power):
    N = -b // 2 - 1
    if N < 0:
        return Q(0)
    series = [Q(1)]
    for j in range(N):
        series.append(series[-1] * Q(2 * j - a, 2 * j + 2))
    R = Pol(series) * P(1 - L)
    if power:
        return -sum(R[j] / (N - j) for j in range(N))
    return R[N]


def beta_pair(a, b):
    """Doubled exponents as in terminal31.Beta. Recur upwards for regular powers."""
    if b <= 1:
        return chart.Beta(a, b)
    if b == 2:
        return chart.unit(Q(2, a)), chart.unit(Q(-4, a * a))
    A, B = beta_pair(a, b - 2)
    return A * Q(b - 2, a + b - 2), B * Q(b - 2, a + b - 2) - A * Q(
        2 * (b - 2), (a + b - 2) ** 2
    )


F = chart.components()[1]


def half(weight):
    pair = [chart.gram(W * weight) for W in F]
    rows = list(chart.reduced(chart.target(pair)))
    total = Pol([])
    res = Q(0)
    pi_term = Q(0)
    for a, b, j, k, P in rows:
        if a % 2 == 0:
            if k == "T":
                assert (a, b, j, "P", -P * Q(1, 2)) in rows
                continue
            assert k == "P" and (a, b, j, "T", -2 * P) in rows
            total += angular(P, a // 2, -b // 2, j)
        else:
            assert a >= -1
            term = sum(v * beta_pair(a + 2 + 2 * i, b + 2)[j] for i, v in enumerate(P))
            if k == "P":
                r = residue(P, a, b, j)
                assert term[1] == 2 * r
                res += r
                if j:
                    pi_term -= residue(P, a, b, 0) / 2
            else:
                assert k == "R" and term[1] == 0
            total += term
    assert total[1] == 2 * res and total[2] == pi_term
    return total * Q(1, 2)


def vals(poly):
    return [str(poly[i]) for i in range(3)]


def run():
    args = Poly.get(tuple("hsluvzwxtpqr")).gens()
    h, s, l, u, v, z, w, x, t, p, q, r = args
    C, Y = chart.positions(*args)

    def area(i, j, k):
        a, b = Y[i]
        c, d = Y[j]
        e, f = Y[k]
        return (c - a) * (f - b) - (d - b) * (e - a)

    A = [area(*f) for f in T]
    assert sum(A) == 1
    sigma = (1, 0, 2, 3, 4, 6, 5)
    reflect = [
        next(i for i, g in enumerate(T) if set(g) == {sigma[k] for k in f}) for f in T
    ]

    def apply(I):
        return tuple(sorted(reflect[i] for i in I))

    bare = half(h**0)
    assert (
        bare[1] == 0
        and 2 * bare[0] == Q(4541, 217728000)
        and 2 * bare[2] == Q(377, 594542592)
    )
    table = {(): bare}
    for k in [1, 2]:
        for I in combinations_with_replacement(range(len(T)), k):
            table[I] = half(prod(A[i] for i in I))

    def full(I):
        a, b = table[I], table[apply(I)]
        assert a[1] == -b[1] and a[2] == b[2]
        return a + b

    for i in range(9):
        assert sum(table[tuple(sorted((i, j)))] for j in range(9)) == table[i,]
    assert sum(table[i,] for i in range(9)) == bare
    S = sum(full((i, i)) for i in range(9))
    assert S[0] == Q(3657837869143, 883562878598400000)
    assert S[2] == Q(1196487283, 8161880702976000)
    first = full((0,))
    assert first[0] * bare[2] != first[2] * bare[0]
    moments = []
    for n in range(1, 17):
        a, b = half((h * p) ** n), half((h * q) ** n)
        assert a[1] == -b[1] and a[2] == b[2]
        moments.append([n, vals(a), vals(b), vals(a + b)])
    return {
        "faces": T,
        "reflection": reflect,
        "ordered_and_full": [
            [I, vals(value), vals(full(I))] for I, value in table.items()
        ],
        "hitting_moments": moments,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
