from flint import fmpq_mat as M, fmpq as Q
from math import prod
from itertools import product
import json
import sympy as s

E = [(-i - 1, i) for i in range(4)] + [
    (4, 0),
    (0, 1),
    (1, 5),
    (5, 3),
    (3, 2),
    (2, 4),
    (4, 5),
]
F = sum([[a, b] for a, b in E], [])
perm = [
    i for v in [-1, -2, -3, -4, 0, 1, 2, 3, 4, 5] for i, x in enumerate(F) if x == v
]
assert sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :]) == 42


def solve(t):
    R = M([[Q(int(i == j), a) for i, a in enumerate(t)] for j in range(11)])
    D = M(
        [
            [int(y == v) - int(w == v) for v in [-1, -2, -3, -4, 0, 1, 2, 3, 4, 5]]
            for y, w in E
        ]
    )
    P = M(33, 33)
    for e in range(11):
        for v in range(10):
            for j in range(3):
                if v >= 4:
                    P[e * 3 + j, 11 + 4 + 3 * (v - 4) + j] = D[e, v]
                elif v // 2 == j:
                    P[e * 3 + j, 11 + v] = D[e, v]

    def form(vs):
        N = M([[D[e, v] for v in vs] for e in range(11)])
        L = N.transpose() * R * N
        return R * N, L.inv(), L.det() * prod(t)

    N, H, U = form(range(4, 10))
    Z = M([[D[i, 0] + D[i, 1]] for i in range(11)])
    Y = R * Z - N * H * N.transpose() * Z
    T = (Z.transpose() * Y)[0, 0] * U
    for e in range(11):
        P[3 * e + 2, e] = Y[e, 0]

    def nodes(first):
        M0, B, C = form([first, first + 1, *range(4, 10)])
        g = M([[1], [-1]] + [[0]] * 6)
        a = B * g
        s = (g.transpose() * a)[0, 0]
        out = []
        w = -1
        for i in range(8):
            u = M([[B[k, i]] for k in range(8)])
            d = 1 / B[i, i]
            B = B - u * u.transpose() * d
            w -= s * d
            for j in (-1, 1):
                out.append((M0 * (a + j * u), d * s / 2))
        assert not B and C * s == T
        return [(M0 * a, w)] + out, C

    X, UA = nodes(0)
    Y, UB = nodes(2)
    val = 0
    for (u, a), (v, b) in product(X, Y):
        for i in range(11):
            P[3 * i, i] = u[i, 0]
            P[3 * i + 1, i] = v[i, 0]
        val += a * b * P.det()
    a, b, c, d, e, x, y = (
        t[0] + t[1],
        t[5],
        t[10],
        t[8],
        t[2] + t[3],
        t[4] + t[6],
        t[7] + t[9],
    )
    D0 = (b + x + c) * (c + y + d) - c * c
    predicted = -4 * b * c * d * D0 * T**7 / (U**4 * (UA * UB) ** 3)
    entry = [str(a) for a in (T, U, UA, UB, D0, val)]
    assert val == predicted
    return entry


def zeta():
    m, P = s.symbols("m P")
    # Exact telescoping certificate in the tail sums.
    A, B, C = s.symbols("A B C")
    D = (14 + (9 - 14 * m) * A + (1 - 4 * m) * B) / (m**2 * (m + 1) ** 2)
    B1 = B - A / m**2
    A1 = A - 1 / m**2
    C1 = C - B / m**2
    # guess a primitive with [1,1/m,1/m²] polynomials
    coeff = s.symbols("h:12")
    G = sum(
        coeff[3 * i + j] * v / m**j
        for i, v in enumerate((1, A, B, C))
        for j in range(3)
    )
    delta = s.cancel(G - G.xreplace({m: m + 1, A: A1, B: B1, C: C1}) - D)
    eqs = [coeff[0]] + s.Poly(s.fraction(delta)[0], m, A, B, C).coeffs()
    ans = next(iter(s.linsolve(eqs, coeff)))
    F = s.expand(G.xreplace(dict(zip(coeff, ans))))
    assert not s.cancel(F - F.xreplace({m: m + 1, A: A1, B: B1, C: C1}) - D)
    result = s.expand(F.subs({m: 1, A: P / 6, B: 7 * P**2 / 360, C: 31 * P**3 / 15120}))
    assert (
        s.expand(result - 31 * P**3 / 2520 - 259 * P**2 / 360 - 28 * P / 3 + 174) == 0
    )
    return [str(F), str(F.subs(m, 1)), str(result)]


if __name__ == "__main__":
    cases = [[1] * 11, list(range(1, 12)), [2, 1, 5, 2, 3, 8, 6, 3, 3, 7, 11]]
    print(
        json.dumps(
            dict(inversions=42, checks=[solve(t) for t in cases], primitive=zeta()),
            indent=2,
        )
    )
