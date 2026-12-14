"""Source-support bounds, extremal circuits and exact endpoint moments."""

from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import comb, factorial, prod
from flint import fmpq as Q, fmpq_mat as Matrix
import json


def check(condition, context):
    if not condition:
        raise ArithmeticError(context)


def digest(data):
    return sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def incidence(edges):
    return Matrix(
        [
            [int(j == u) - int(j == v) for j in range(max(max(e) for e in edges))]
            for u, v in edges
        ]
    )


def metric(edges, times, support):
    """Solve potentials with the last vertex grounded. Orient cycles by the stacked determinant."""
    B = incidence(edges)
    V = B.ncols() + 1
    E = len(edges)
    n = E - V + 1
    rows = B.tolist()
    tree = []
    for j in reversed(range(E)):
        if Matrix([rows[e] for e in tree + [j]]).rank() > len(tree):
            tree.append(j)
    check(len(tree) == V - 1, "Disconnected")
    chords = [e for e in range(E) if e not in tree]
    T = Matrix([rows[e] for e in tree]).inv()
    A = -Matrix([rows[e] for e in chords]) * T
    cycles = [
        [int(e == c) if e in chords else int(A[j, tree.index(e)]) for e in range(E)]
        for j, c in enumerate(chords)
    ]
    if Matrix(B.transpose().tolist() + cycles).det() < 0:
        cycles[0] = [-x for x in cycles[0]]
    C = Matrix(cycles)
    check(C * B == Matrix(n, V - 1), "Cycles")
    W = Matrix([[x / times[e] for x in row] for e, row in enumerate(B.tolist())])
    L = B.transpose() * W
    U = L.det() * prod(times)
    check(
        U
        == (
            C
            * Matrix(
                [[x * t for x in row] for t, row in zip(times, C.transpose().tolist())]
            )
        ).det(),
        "Tree sum",
    )
    Y = W * (L.inv() * B.transpose() * Matrix(support))
    return C, U, Y


def volume(C, Y):
    H = Y.ncols()
    n = C.nrows()
    rows = [
        [C[r, e] * Y[e, i] for e in range(Y.nrows())]
        for i in range(H)
        for r in range(n)
    ]
    return Matrix(rows)


def solve(edges, times, support):
    C, U, Y = metric(edges, times, support)
    V = volume(C, Y)
    cof = Matrix([row[1:] for row in V.tolist()]).det()
    D = cof / (times[0] * U ** Y.ncols())
    check(
        V * Matrix([[t] for t in times]) == Matrix(V.nrows(), 1), "Radial null vector"
    )
    return D, U, Y


def path(n):
    E = [(j, j + 1) for j in range(n + 1)] + [(j, j + 2) for j in range(n)]
    return E, [[int(j == 0), int(j == n)] for j in range(len(E))]


def grow(times, n, x, y):
    R = times[n - 1]
    return times[: n - 1] + [R / y, x * R / (1 - y)] + times[n:] + [
        (1 - x) * R / (1 - y)
    ], R**2 / (y**2 * (1 - y) ** 3)


def path_checks():
    table = []
    for seed in range(3):
        times = [Q(1), Q(seed + 2), Q(seed**2 + 4)]
        S = sum(times)
        a, b, l, r = 1 - times[0] / S, 1 - times[1] / S, -times[1] / S, -times[0] / S
        predicted = 1 / S**3
        for n in range(1, 13):
            if n > 1:
                x = Q(n + 1, n + seed + 5)
                y = Q(seed + 2, 2 * n + seed + 3)
                times, jac = grow(times, n, x, y)
                predicted *= x ** (n - 1) * y * abs(r) / jac
                b, l, r = 1 - x + x * (1 - y) * b, -x * l, -(1 - y) * r
            edges, F = path(n)
            D, U, Y = solve(edges, times, F)
            check(
                (D, Y[0, 0], Y[n, 1], Y[0, 1], Y[n, 0]) == (predicted, a, b, l, r),
                ("Path", n),
            )
            table.append([seed, n, *map(str, (D, U, a, b, l, r))])
    return dict(charts=len(table), sha256=digest(table), example=table[3])


def ladder(n):
    d = n - 1
    a = [0, *range(2, d + 3), 1]
    b = [0, *range(d + 3, 2 * d + 3), 1]
    c = [0, 2 * d + 3, 1]
    E = [edge for block in (a, b, c) for edge in zip(block, block[1:])]
    E += [(a[j + 1], b[j]) for j in range(1, d)]
    F = [[0] * 3 for _ in E]
    for j, e in enumerate((0, d + 1, 2 * d + 2, 2 * d + 3)):
        F[e][j % 3] = 1 if j < 3 else -1
    cotree = list(range(d + 2, 2 * d + 2)) + [2 * d + 4]
    return E, F, cotree


def lift(E, F, t, I, H):
    V = max(max(e) for e in E) + 1
    edges = E[:]
    times = t[:]
    support = [row + [0] for row in F]
    for i, e in enumerate(I):
        u, v = edges[e]
        edges[e] = (u, V + i)
        edges.append((V + i, v))
        support[e][-1] = 1
        support.append([0] * H)
        x = Q(1 + (i + H) % 6, 7)
        times[e] = t[e] * x
        times.append(t[e] * (1 - x))
    return edges, support, times, list(range(len(E), len(edges)))


def sharp_checks():
    table = []
    for n in range(2, 11):
        for seed in range(3):
            edges, F, I = ladder(n)
            t = [Q(1 + (j**2 + 2 * j + 3) * seed % 31) for j in range(len(edges))]
            for H in range(3, 7):
                if H > 3:
                    edges, F, t, I = lift(edges, F, t, I, H)
                check(len(edges) == n * H + 1 and len(set(edges)) == len(edges), "Size")
                B = incidence(edges)
                check((B.transpose() * Matrix(F)).rank() == H, "Independent sources")
                check(
                    abs(
                        Matrix(
                            [row for j, row in enumerate(B.tolist()) if j not in I]
                        ).det()
                    )
                    == 1,
                    "Cotree",
                )
                D, U, Y = solve(edges, t, F)
                check(D != 0, "Density")
                if H > 3:
                    check(U == oldU and abs(D * U) == abs(oldD), "Subdivision")
                oldU, oldD = U, D
                for k in range(1, H + 1):
                    support = sum(
                        any(row[j] for j in [1, 2, 0, 3, 4, 5][:k]) for row in F
                    )
                    check(support == max(k, (k - 3) * n + 4), "Support")
                table.append([seed, n, H, str(D), str(U)])
    return dict(
        charts=len(table),
        sha256=digest(table),
        examples=[r for r in table if r[0] == 0 and r[2] == 3 and r[1] <= 6],
    )


def triple_checks():
    results = []
    for n in range(2, 7):
        edges, _, _ = ladder(n)
        E = len(edges)
        times = [Q(1 + (i**2 + 3 * i + 7) % 53) for i in range(E)]
        C, _, transfer = metric(
            edges, times, [[int(j == k) for k in range(E)] for j in range(E)]
        )
        for active in combinations(range(E), 3):
            Y = Matrix([[row[j] for j in active] for row in transfer.tolist()])
            V = volume(C, Y)
            rank = V.rank()
            check(rank < 3 * n, "Triple should vanish")
            results.append([n, active, rank])
    return dict(triples=len(results), sha256=digest(results))


def cross(n, i, j):
    f = factorial
    return Q(
        (-1) ** (n * (i + j)) * f(i) * f(i + 1) * f(j) * f(j + 1),
        f(n + i) * f(n + j) * f(n + 1 + i + j),
    )


def rising(a, m):
    return prod(range(a, a + m))


def inverted(n, m, k, i, j):
    p, u, v = n + 2 + i + j, 2 + i, 2 + j
    return sum(
        Q(
            (-1) ** h
            * comb(m, h)
            * comb(k, h)
            * factorial(h)
            * rising(u + h, m - h)
            * rising(v + h, k - h),
            rising(p + h - 1, h) * rising(p + 2 * h, m - h) * rising(p + 2 * h, k - h),
        )
        * cross(n, i + h, j + h)
        for h in range(min(m, k) + 1)
    )


@cache
def direct(n, m, k, i, j):
    """Integrate all four marked entries over the split variables without using direct-current identities."""
    f = factorial
    if n == 1:
        return sum(
            Q(
                (-1) ** (i + j + u + v) * comb(m, u) * comb(k, v) * f(j + u) * f(i + v),
                f(i + j + u + v + 2),
            )
            for u in range(m + 1)
            for v in range(k + 1)
        )
    return sum(
        Q(
            (-1) ** (n - 1 + i + j) * comb(k, h) * f(n - 1 + i + h) * f(k - h),
            f(n + i + k) * (j + h + 1) * (j + h + 2),
        )
        * direct(n - 1, m, h, i, j + 1)
        for h in range(k + 1)
    )


def moment_checks():
    rows = []
    for n in range(1, 11):
        for m, k, i, j in product(range(9), repeat=4):
            if m + k + i + j > 8:
                continue
            z = direct(n, m, k, i, j)
            check(z == inverted(n, m, k, i, j), ("Joint", n, m, k, i, j))
            rows.append([n, m, k, i, j, str(z)])
    return dict(
        moments=len(rows),
        sha256=digest(rows),
        examples=[
            r
            for r in rows
            if r[0] == 5 and r[1:5] in ([0] * 4, [1, 1, 0, 0], [0, 0, 1, 1], [2] * 4)
        ],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                zeros=triple_checks(),
                path=path_checks(),
                ladder=sharp_checks(),
                integrals=moment_checks(),
            ),
            sort_keys=True,
            indent=1,
        )
    )
