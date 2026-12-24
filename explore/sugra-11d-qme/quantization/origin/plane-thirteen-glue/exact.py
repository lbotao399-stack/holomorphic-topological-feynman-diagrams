"""Exact rational ranks of the two simultaneous position restrictions."""

from functools import cache
from itertools import permutations
from math import comb, gcd, prod
from pathlib import Path
from runpy import run_path

from flint import fmpz_mpoly_ctx

src = Path(__file__).resolve().parents[1]
ss = run_path(str(src / "plane-thirteen-five" / "split.py"))
ring = fmpz_mpoly_ctx.get(tuple("abcd"))
a, b, c, d = ring.gens()
one = ring.constant(1)


def power_sum(n, E):
    q = [n]
    for i in range(1, 6):
        q.append(
            sum(
                (-1) ** (j + 1) * E[j] * (q[i - j] if i != j else j)
                for j in range(1, min(i + 1, len(E)))
            )
        )
    return q


def det(M):
    return sum(
        (-1) ** sum(i > j for k, i in enumerate(t) for j in t[k + 1 :])
        * prod(row[i] for row, i in zip(M, t, strict=True))
        for t in permutations(range(len(M)))
    )


def product(A, B):
    return [
        [
            sum(x * y for x, y in zip(row, col, strict=True))
            for col in zip(*B, strict=True)
        ]
        for row in A
    ]


def quartic():
    """Multiplication by t in the quartic quotient and the inverse of Q' up to determinant."""
    T = [[0, 0, 0, -c], [1, 0, 0, b], [0, 1, 0, -a], [0, 0, 1, 0]]
    slots = range(4)
    powers = [[[int(i == j) for j in slots] for i in slots]]
    for _ in range(7):
        powers.append(product(T, powers[-1]))
    D = [
        [4 * powers[3][i][j] + 2 * a * T[i][j] - b * int(i == j) for j in slots]
        for i in slots
    ]
    delta = det(D)
    C = [
        [
            (-1) ** (i + j)
            * det(
                [
                    [D[k][index] for index in slots if index != i]
                    for k in slots
                    if k != j
                ]
            )
            for j in slots
        ]
        for i in slots
    ]
    assert product(D, C) == [[delta * int(i == j) for j in slots] for i in slots]
    L = [product(t, C)[3][0] for t in powers]
    K = [product(t, product(C, C))[3][0] for t in powers]
    return delta, L, K


def p42():
    # Lists have coefficients of z^(h-i) w^i in order of increasing i.
    delta, L, K = quartic()
    q = power_sum(4, [1, 0, a, b, c])
    P = [
        [[x] for x in q],
        [[0, 0], [0, 0], [1, 0], [0, 1], [-a, 0], [b, -a]],
        [[L[k + 2], 2 * L[k + 1], L[k]] for k in range(5)],
        [[K[k + 3], 3 * K[k + 2], 3 * K[k + 1], K[k]] for k in range(4)],
    ]
    U = [4 * a**2 - 16 * c, -4 * a * b, 3 * b * b, -8 * b * c]
    assert L[3] * U[0] + 2 * L[2] * U[1] + L[1] * U[2] == 0
    assert L[3] * U[1] + 2 * L[2] * U[2] + L[1] * U[3] == 0
    assert K[4] * U[0] + 3 * K[3] * U[1] + 3 * K[2] * U[2] + K[1] * U[3] == 0

    def proj(h, C):
        if h <= 1:
            return C
        if h == 2:
            return [
                (C[0] * L[1] - C[2] * L[3]) / delta**2,
                (C[1] * L[1] - 2 * C[2] * L[2]) / delta**2,
            ]
        return [sum(g * r for g, r in zip(U, C, strict=True)) / delta**3]

    @cache
    def term(i, k):
        V = [
            [comb(i, h) * (-1) ** (i - h) * x * (delta if h else one) for x in P[h][k]]
            for h in range(i + 1)
        ]
        V[0][0] += 2**i * (2 * d ** (k // 2) if k % 2 == 0 else 0)
        return V

    def tagged(t):
        V = [[one]]
        for i, k in t:
            U = term(i, k)
            Y = [[0] * (h + 1) for h in range(len(V) + i)]
            for h, F in enumerate(V):
                for j, G in enumerate(U):
                    for index, r in enumerate(F):
                        for m, s in enumerate(G):
                            Y[h + j][index + m] += r * s
            V = Y
        return [g for h, f in enumerate(V) for g in proj(h, f)]

    return [one, 0, a - d, b, c - a * d, -b * d, -c * d], tagged


def p33():
    E = [one, 0, a + c, b + d, a * c, a * d + b * c, b * d]
    Q = power_sum(3, [1, 0, a, b])
    R = power_sum(3, [1, 0, c, d])
    S = [0, 0, 1, 0, -a, b]
    T = [0, 0, 1, 0, -c, d]

    def tagged(t):
        V = [1, 0, 0, 0]
        for i, k in t:
            A = (-1) ** i * Q[k] + R[k]
            B = i * (-1) ** (i - 1) * S[k]
            C = i * T[k]
            V = [
                A * V[0],
                A * V[1] + B * V[0],
                A * V[2] + C * V[0],
                A * V[3] + B * V[2] + C * V[1],
            ]
        return V

    return E, tagged


def cols(h):
    return [
        (t, g)
        for t in ss["tags"](6, h)
        for g in ss["mons"](35 - sum(k for i, k in t), 6)
    ]


def mat(h, k):
    E, T = p42() if k == 42 else p33()

    @cache
    def exp(g):
        return E[g[0]] * exp(g[1:]) if g else one

    terms = cache(T)
    A = {}
    for j, (t, g) in enumerate(cols(h)):
        for i, Q in enumerate(terms(t)):
            for mon, r in (exp(g) * Q).to_dict().items():
                A.setdefault((i, *mon), {})[j] = int(r)
    return list(A.values())


def exact(A):
    """Sparse integer row reduction with content removal."""
    B = {}
    for row in sorted(A, key=len):
        while row:
            k = min(row)
            v = row[k]
            if k not in B:
                B[k] = row
                break
            V = B[k]
            w = V[k]
            g = gcd(v, w)
            v //= g
            w //= g
            row = {i: r * w for i, r in row.items()}
            for i, u in V.items():
                y = row.get(i, 0) - v * u
                if y:
                    row[i] = y
                else:
                    row.pop(i, None)
            if row:
                div = gcd(*row.values())
                if div > 1:
                    row = {i: x // div for i, x in row.items()}
    return len(B)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for h, r in enumerate([622, 1107, 1444], 1):
        A = mat(h, 42) + mat(h, 33)
        result = exact(A)
        print(
            "degree", h, "rows columns rank", len(A), len(cols(h)), result, flush=True
        )
        assert result == r


if __name__ == "__main__":
    main()
