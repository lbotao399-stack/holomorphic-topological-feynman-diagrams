from functools import cache
from itertools import combinations
from math import prod
from flint import fmpq_mat as M, fmpq as Q
from sympy import symbols, Poly, diff, expand
import json


def density(n, t):
    a = [t[3 * i] + t[3 * i + 1] for i in range(n)]
    b = [t[3 * i + 2] for i in range(n - 1)]
    H = M(
        [
            [
                Q(
                    int(i == j)
                    * (a[i] + int(i > 0) * b[i - 1] + int(i < n - 1) * b[min(i, n - 2)])
                )
                - (b[min(i, j)] if abs(i - j) == 1 else 0)
                for i in range(n)
            ]
            for j in range(n)
        ]
    ).inv()
    x = []
    for i in range(n - 1):
        X = H[i, i + 1] / H[i + 1, i + 1]
        Y = H[i, i + 1] / H[i, i]
        x.extend([X * (1 - Y) / (1 - X), Y * (1 - X) / (1 - Y)])
    f = H[0, n - 1]
    assert prod(x) == f * f / (H[0, 0] * H[n - 1, n - 1])
    # Tangent map dlog x, taking a_n as scale
    basis = [[(i, 1)] for i in range(n - 1)] + [
        [(i, 1), (i + 1, -1)] for i in range(n - 1)
    ]
    D = M(2 * n - 2, 2 * n - 2)
    for j, col in enumerate(basis):
        g = [sum(s * H[k, r] for r, s in col) for k in range(n)]
        for i in range(n - 1):
            z = H[i, i + 1]
            l, r = H[i, i], H[i + 1, i + 1]
            dz, dl, dr = -g[i] * g[i + 1], -g[i] ** 2, -g[i + 1] ** 2
            D[2 * i, j] = dz / z + (dl - dz) / (l - z) - dl / l - (dr - dz) / (r - z)
            D[2 * i + 1, j] = (
                dz / z + (dr - dz) / (r - z) - dr / r - (dl - dz) / (l - z)
            )
    rho = Q(1)
    for j in range(2 * n - 3):
        rho *= 1 - x[j] * x[j + 1]
    vals = abs(D.det()) * rho / prod((1 + v) ** 2 for v in x)
    T = 1 / H.det()
    assert vals * f / (prod(a) * a[-1]) == 1 / T**3
    return f, T, vals


def setup(n, t):
    E = []
    for i in range(n):
        E.extend([(2 * i - 2, 2 * i), (2 * i - 1, 2 * i + 1)])
        if i < n - 1:
            E.append((2 * i, 2 * i + 1))
    m = len(E)
    R = M([[Q(int(i == j), t[i]) for i in range(m)] for j in range(m)])
    slots = [-2, -1, 2 * n - 2, 2 * n - 1]
    inner = list(range(2 * n - 2))
    D = M([[int(i == a) - int(i == b) for i in slots + inner] for a, b in E])

    def pick(M0, idx):
        return M([[M0[i, j] for j in idx] for i in range(m)])

    N = pick(D, range(4, 4 + len(inner)))
    L = N.transpose() * R * N
    U = L.det() * prod(t)
    X = pick(D, [0])
    Y = pick(D, [3])
    Xs = X + pick(D, [1])
    Ys = Y + pick(D, [2])
    V = R * Xs - R * N * L.inv() * N.transpose() * R * Xs
    T = U * (Xs.transpose() * V)[0, 0]
    I = M(3 * m, 2 * m)
    for e in range(m):
        for j in range(4):
            I[3 * e + j // 2, j] = D[e, j]
        for j in inner:
            for k in range(3):
                I[3 * e + k, 4 + 3 * j + k] = D[e, 4 + j]
    co = []
    for row in combinations(range(m), n - 1):
        rest = [i for i in range(m) if i not in row]
        for col in combinations(rest, n - 1):
            spec = [i for i in rest if i not in col]
            w = prod(V[i, 0] for i in spec)
            if not w:
                continue
            sides = [0 if i in row else 1 if i in col else 2 for i in range(m)]
            minor = M(
                [
                    [I[k, j] for j in range(2 * m)]
                    for k in range(3 * m)
                    if k % 3 != sides[k // 3]
                ]
            )
            d = minor.det()
            if d:
                co.append((row + tuple(j + m for j in col), d * w * (-1) ** (n - 1)))
    F = [x for e in E for x in e]
    perm = [j for a in slots for j, x in enumerate(F) if x == a]
    for i in inner:
        incoming = 3 * (i // 2) + i % 2
        perm.extend(
            (2 * incoming + 1, 2 * (3 * (i // 2) + 2) + i % 2, 2 * (incoming + 3))
        )
    assert sorted(perm) == list(range(2 * m))
    assert sum(y < x for i, x in enumerate(perm) for y in perm[i + 1 :]) % 2 == 1
    return R, N, X, Y, Xs, Ys, co, T, U


def compute(n, t, jobs):
    f, T0, jac = density(n, t)
    R, N, X, Y, Xs, Ys, co, T, U = setup(n, t)
    assert T == T0
    m = 3 * n - 1
    columns = 2 * n - 1
    S = M(2 * m, 2 * columns)
    for k, Z in enumerate((Xs, Ys)):
        for i in range(m):
            S[k * m + i, k * columns] = Z[i, 0]
            for j in range(columns - 1):
                S[k * m + i, k * columns + j + 1] = N[i, j]
    ans = []
    for c, s, L, W in jobs:
        assert c * c + s * s == 1
        r = M(
            [
                [R[i % m, j % m] * (1 if i // m == j // m else c) for i in range(2 * m)]
                for j in range(2 * m)
            ]
        )
        d = M(
            [
                [R[i % m, j % m] * (1 if i // m == j // m else 0) for i in range(2 * m)]
                for j in range(2 * m)
            ]
        )
        b = M([[L * X[i, 0]] for i in range(m)] + [[W * Y[i, 0]] for i in range(m)])
        covariance = S * (S.transpose() * r * S).inv() * S.transpose()
        mean = d * (b - covariance * r * b)
        covariance = d * covariance * d / 2

        @cache
        def wick(bag):
            if not bag:
                return 1
            p = bag[0]
            tail = bag[1:]
            return mean[p, 0] * wick(tail) + sum(
                covariance[p, j] * wick(tail[:i] + tail[i + 1 :])
                for i, j in enumerate(tail)
            )

        observed = sum(w * wick(bag) for bag, w in co)
        wick.cache_clear()
        u, v = symbols("u v")
        expr = v
        for _ in range(n - 1):
            expr = expand(
                u * diff(expr, v) - v * diff(expr, u) + 2 * L * W * f * v * expr
            )
        derivative = Q(str(expr.subs({u: str(c), v: str(s)})))
        expected = (-1) ** n * (T / U) ** n * derivative / (2 ** (n - 1) * s**n * T)
        assert observed == expected, (n, observed, expected)
        ans.append(list(map(str, [c, L, W, observed])))
    return dict(
        n=n,
        t=t,
        nonzero_minors=len(co),
        effective=list(map(str, [T, U, f, jac])),
        tests=ans,
    )


jobs = [
    (Q(3, 5), Q(4, 5), Q(1), Q(2)),
    (Q(-5, 13), Q(12, 13), Q(3, 2), Q(-7, 4)),
    (Q(0), Q(1), Q(2), Q(-1)),
]
out = [
    compute(n, [1 + (j * j + 3 * j + 2 * n) % 17 for j in range(3 * n - 1)], jobs)
    for n in range(2, 5)
]
print(json.dumps(out, indent=2))
