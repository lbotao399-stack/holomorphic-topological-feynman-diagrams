"""Direct all-cofactor and all-current-minor tests on a nonadjacent path attachment."""

from itertools import combinations
from functools import cache
from math import comb, factorial, prod
from hashlib import sha256
import json
from flint import fmpq_mat as M, fmpq as Q, fmpz_mpoly_ctx

edges = ((0, 2), (2, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1))
cycles = ((-1, -1, -1, 0, 0, 1, 1), (0, 0, 0, 1, 1, -1, -1))
routes = ((0, 0, 1), (0, 0, 0), (1, 0, 0), (0, 0, 0), (-1, 1, 0), (0, 0, -1), (0, 0, 0))


def digest(seq):
    return sha256(
        json.dumps(seq, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def subsets(n, lo=0, hi=None):
    for i in range(lo, (n if hi is None else hi) + 1):
        yield from combinations(range(n), i)


def incidence(E):
    return [
        [int(u == j) - int(v == j) for j in range(max(max(e) for e in E))] for u, v in E
    ]


def support():
    B = incidence(edges)
    L = M(B).transpose() * M(B)
    A = [[int(L[v, j]) for v in range(5)] for j in (2, 4)]
    ring = fmpz_mpoly_ctx.get(tuple("abcdefg") + tuple("p" + str(i) for i in range(5)))
    a, b, c, d, e, f, g, *P = ring.gens()
    z = a, b, c, d, e, f, g

    def det(rows):
        @cache
        def rec(T):
            if not T:
                return ring.constant(1)
            row = rows[len(rows) - len(T)]
            return sum(
                (-1) ** h * row[i] * rec(T[:h] + T[h + 1 :]) for h, i in enumerate(T)
            )

        return rec(tuple(range(len(rows))))

    Lap = [
        [sum(z[k] * B[k][i] * B[k][j] for k in range(7)) for j in range(5)]
        for i in range(5)
    ]
    tau = det(Lap)

    def cramer(u):
        return [
            det([row[:j] + [u[i]] + row[j + 1 :] for i, row in enumerate(Lap)])
            for j in range(5)
        ]

    Z = [cramer(u) for u in A] + [P]
    V = [
        [r[k] * sum(x * y for x, y in zip(bk, u)) for k, bk in enumerate(B)]
        for u in Z
        for r in cycles
    ]
    target = (
        -2
        * c
        * (a - b)
        * (d - e)
        * (f + g)
        * (f * P[0] + g * P[1])
        * (a * (P[0] - P[2]) + b * (P[2] - P[3]) + 2 * c * (P[1] - P[3]))
    )
    for j in range(7):
        assert det([r[:j] + r[j + 1 :] for r in V]) == (-1) ** j * tau**2 * target
    by_mask = {}
    for expo, coef in target.terms():
        h = tuple(map(int, expo))
        by_mask.setdefault(h[7:], []).append((h[:7], int(coef)))
    data = []
    for S in subsets(7, 1, 6):
        B0 = [B[e] for e in S]
        rho = M(B0).rank()
        forest = 2 * (M(B0 + A).rank() - 2)

        def cr(I):
            return M([[row[i] for i in I] for row in cycles]).rank()

        cap0 = min(forest, 2 * rho - max(0, len(S) - cr(S)))
        W = [
            (J, cr([i for i in S if any(v in edges[i] for v in J)])) for J in subsets(5)
        ]
        for h, monomials in sorted(by_mask.items()):
            mat = min(2 - sum(h[v] for v in J) + r for J, r in W)
            cap1 = min(forest, 2 * rho - max(0, len(S) - mat))
            actual = max(sum(x[i] for i in S) for x, y in monomials)
            assert actual <= cap1 <= cap0
            data.append([S, h, cap0, cap1, actual])
    gains = [row for row in data if row[2] > row[3]]
    exact = [row for row in gains if row[3] == row[4]]
    return dict(
        monomials=len(target),
        masks=len(by_mask),
        tests=len(data),
        strict=len(gains),
        sharp=len(exact),
        example=exact[:1],
        sha256=digest(data),
    )


def solve(E, C, F, t):
    # Loop-current coordinates. Determine the orientation from the unit incidence.
    B = M(incidence(E))
    assert M(C) * B == M(len(C), B.ncols())
    assert M(B.transpose().tolist() + [list(r) for r in C]).det() > 0
    T = M([[x * int(i == j) for j in range(len(t))] for i, x in enumerate(t)])
    R = M(C) * T * M(C).transpose()
    F = M(F)
    Y = F - M(C).transpose() * R.inv() * M(C) * T * F
    assert M(C) * T * Y == M(len(C), 3)
    assert B.transpose() * (F - Y) == M(B.ncols(), 3)
    V = [[r[i] * Y[i, h] for i in range(len(t))] for h in range(3) for r in C]
    D = [
        (-1) ** i * M([row[:i] + row[i + 1 :] for row in V]).det() / t[i] / R.det() ** 3
        for i in range(len(t))
    ]
    assert all(x == D[0] for x in D)
    R0 = sum(Y[i, 0] ** 2 * t[i] for i in range(len(t)))
    return D[0], R.det(), R0, Y, len(V) - M(V).rank()


def transfer():
    G = tuple(tuple(7 if i == 5 else i for i in pair) for pair in edges) + (
        (3, 5),
        (5, 6),
        (6, 4),
    )
    C = tuple(row + (0, 0, 0) for row in cycles) + (
        tuple(-f[0] for f in routes) + (1, 1, 1),
    )
    data = []
    check = 0
    for q in range(12):
        t = [Q(1 + (q * (j + 1) ** 2 + j) % 13, 1 + (q + j) % 4) for j in range(10)]
        D, U, R, Y, loss = solve(edges, cycles, routes, t[:7])
        assert D < 0 and loss == 0
        x = R / (R + sum(t[7:]))
        for d in (2, 3):
            for s in (-3, 0, 1, 4):
                a = (1, s, s if d == 3 else 1)
                F = [tuple(z * b for z, b in zip(f, a)) for f in routes] + [
                    (0, 0, 0),
                    (0, 1, 0),
                    (0, 0, 1),
                ]
                V, W, _, Z, loss = solve(G, C, F, t)
                assert W == U * (sum(t[7:]) + R)
                assert (
                    V
                    == D * x * (1 - x) ** 2 * s ** (2 * (d - 1)) / (sum(t[7:]) + R) ** 3
                )
                assert loss == (0 if s else 2 * (d - 1))
                assert Z[7, 0] == Z[8, 0] == Z[9, 0] == x
                values = []
                for J in subsets(3, 1):
                    for I in combinations(range(7), len(J)):
                        minor = lambda A, I, J: M(
                            [[A[i, h] for h in J] for i in I]
                        ).det()
                        if 0 in J:
                            lifted = minor(Z, I, J)
                        else:
                            lifted = minor(Z, I, J) - minor(Z, (7,) + I, (0,) + J)
                        assert lifted == (1 - x) * prod(a[j] for j in J) * minor(
                            Y, I, J
                        )
                        values.append(str(lifted))
                        check += 1
                data.append([q, d, s, str(V), loss, digest(values)])
    beta = []
    for a in range(10):
        for b in range(10):
            f = sum((-1) ** i * comb(a, i) * Q(1, 5 + i + b) for i in range(a + 1)) / 2
            assert f == Q(factorial(a) * factorial(4 + b), 2 * factorial(5 + a + b))
            beta.append([a, b, str(f)])
    return dict(
        charts=len(data),
        minors=check,
        sha256=digest(data),
        examples=data[:4],
        beta_sha256=digest(beta),
    )


if __name__ == "__main__":
    print(json.dumps(dict(support=support(), transfer=transfer()), indent=1))
