"""Invariant Euler characteristics in the first three lengths of the overlap.
The prime is only for exact cyclotomic character evaluation.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, isqrt

P = 1000000009
assert all(P % d for d in range(2, isqrt(P) + 1)) and (P - 1) % 9 == 0
e = next(w for k in range(2, 100) if pow(w := pow(k, (P - 1) // 9, P), 3, P) != 1)
omega = pow(e, 3, P)
o2 = omega**2 % P
ginv = pow(omega - o2, -1, P)


def mat(a, b, c):
    return tuple(map(tuple, [a, b, c]))


def diag(a, b, c):
    return mat([a, 0, 0], [0, b, 0], [0, 0, c])


def scale(s, A):
    return tuple(tuple(x * s % P for x in row) for row in A)


IDENTITY = diag(1, 1, 1)
G = (
    mat([0, 1, 0], [0, 0, 1], [1, 0, 0]),
    diag(1, omega, o2),
    scale(pow(e, -1, P), diag(1, 1, omega)),
    scale(ginv, mat([1, 1, 1], [1, omega, o2], [1, o2, omega])),
)


def mul(A, B):
    return tuple(
        tuple(sum(u * v for u, v in zip(r, c)) % P for c in zip(*B)) for r in A
    )


def tr(A):
    return sum(r[i] for i, r in enumerate(A)) % P


def det(A):
    return (
        sum(
            A[0][j]
            * (
                A[1][(j + 1) % 3] * A[2][(j + 2) % 3]
                - A[1][(j + 2) % 3] * A[2][(j + 1) % 3]
            )
            for j in range(3)
        )
    ) % P


# tr(P), tr(P*), tr(H), det(H), with P here the degree-one representation.
def rep(A):
    assert det(A) == 1
    a = sum(x**3 for x in A[0]) % P
    b = 6 * sum(row[0] * row[1] * row[2] for row in zip(*A)) % P
    c = A[0][0] * A[0][1] * A[0][2] % P
    d = (
        sum(
            A[0][u] * A[1][v] * A[2][w]
            for u, v, w in product(range(3), repeat=3)
            if len({u, v, w}) == 3
        )
        % P
    )
    k = (a * d - b * c) % P
    assert k**3 % P == 1
    for u, v in [(1, 2), (0, 1), (1, 1), (1, 0), (2, 1)]:
        x = a * u + c * v
        y = b * u + d * v
        assert (x * (y**3 + 27 * x**3) - k * u * (v**3 + 27 * u**3)) % P == 0
    return tr(A), (tr(A) ** 2 - tr(mul(A, A))) * pow(2, -1, P) % P, (a + d) % P, k


def group():
    A = [IDENTITY]
    S = {IDENTITY}
    for a in A:
        for b in G:
            if (x := mul(a, b)) not in S:
                S.add(x)
                A.append(x)
    return A


@lru_cache(None)
def h(a, b, c, n):
    if n < 0:
        return 0
    if n == 0:
        return 1
    return (a * h(a, b, c, n - 1) - b * h(a, b, c, n - 2) + c * h(a, b, c, n - 3)) % P


# u=0 gives a middle term, u=1 a translation multiple.
# b=0 means no fourth-degree test. Otherwise b is its horizontal degree.
def profiles():
    for u in (0, 1):
        for b in range(5):
            v = int(b > 0)
            for f, r, t in product(range(3), range(6), range(6)):
                if 2 * f + r + t + v + u != 5:
                    continue
                j = v - f - r - t - u
                if j > -3:
                    continue
                n = 8 - u + t - v * (4 - b)
                for M in range(n // 2 + 1):
                    N = n - 2 * M
                    twist = 8 - (v - f - r - t + N + M) + r - N - [0, 0, 1, 1, 3][b]
                    yield u, b, f, r, t, N, M, j, twist


# The quotient by the translation has matching twists in each image.
# Positive and negative twists can thus be handled separately.
def euler(A):
    a, b, T, d = A
    i = d * d % P
    X = defaultdict(int)
    for u, B, f, r, t, N, M, j, twist in profiles():
        z = (
            h(a, b, 1, f)
            * h(b, a, 1, r)
            * h(a, b, 1, t)
            * h(a, b, 1, N)
            * h(b, a, 1, M)
            * pow(d, (r - N) % 3, P)
            * [1, b, a * i, i, b * i][B]
        )
        w = h(i * T % P, i, 0, twist) if twist >= 0 else -d * h(T, d, 0, -twist - 2)
        X[j, twist, B] = (X[j, twist, B] + (-1) ** u * z * w) % P
    return X


def norm(a):
    x = a % P
    return x - P if x > P // 2 else x


def bound():
    def k(n):
        return comb(n + 2, 2)

    return sum(
        k(f) * k(r) * k(t) * k(N) * k(M) * [1, 3, 3, 1, 3][b] * abs(twist + 1)
        for u, b, f, r, t, N, M, j, twist in profiles()
    )


def phi(A, B, p):
    # Convert a degree-four monomial to (axis, coefficient).
    assert sum(p) == 4
    if 4 in p:
        return p.index(4), B**3 + 54 * A**3
    if 3 in p:
        return p.index(1), 27 * A**3
    if 0 in p:
        return p.index(0), -9 * A * A * B
    return p.index(2), 3 * A * B * B


def check_quartics():
    # Homogeneous quartic identities need just five independent evaluations.
    for A, B in [(1, b) for b in range(5)] + [(0, 1)]:
        cubic = [(tuple(3 * (i == j) for i in range(3)), A) for j in range(3)] + [
            ((1, 1, 1), B)
        ]
        for i in range(3):
            row = [0] * 3
            for p, c in cubic:
                k, w = phi(A, B, tuple(e + (j == i) for j, e in enumerate(p)))
                row[k] += w * c
            assert row == [4 * A * (B**3 + 27 * A**3) * (i == j) for j in range(3)]
        for g in product(range(4), repeat=3):
            if sum(g) != 3:
                continue
            for i in range(3):
                j = (i + 1) % 3
                row = [0] * 3
                for p, c in cubic:
                    multiplier = p[i] * g[j] - p[j] * g[i]
                    if not multiplier:
                        continue
                    q = tuple(p[k] + g[k] - (k == i) - (k == j) for k in range(3))
                    h, w = phi(A, B, q)
                    row[h] += w * multiplier * c
                assert row == [0, 0, 0]


if __name__ == "__main__":
    check_quartics()
    Q = group()
    assert len(Q) == 648
    assert 2 * bound() < P
    print("quartic identities verified")
    print(
        "order",
        len(Q),
        "trace tuples",
        len(Counter(map(rep, Q))),
        "absolute bound",
        bound(),
    )
    X = defaultdict(int)
    for a, n in Counter(map(rep, Q)).items():
        for k, x in euler(a).items():
            X[k] = (X[k] + n * x) % P
    D = {k: norm(v * pow(len(Q), -1, P)) for k, v in X.items()}
    print("length h0 h1 chi by_horizontal_degree_0_through_4")
    for j in (-5, -4, -3):
        H0 = sum(v for (q, twist, b), v in D.items() if j == q and twist >= 0)
        H1 = -sum(v for (q, twist, b), v in D.items() if j == q and twist < 0)
        assert all((twist + 1) * v >= 0 for (q, twist, b), v in D.items())
        print(
            j,
            H0,
            H1,
            H0 - H1,
            *[
                sum(v for (q, twist, B), v in D.items() if j == q and b == B)
                for b in range(5)
            ],
        )
    print("total", sum(D.values()))
    assert sum(D.values()) == -1516
