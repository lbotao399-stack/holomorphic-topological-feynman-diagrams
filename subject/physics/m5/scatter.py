"""Four highest roots. Exact ribbon reflection and comparison to projected unit steps."""

import sys
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from braid import ONE, ZERO, Braids


def diagonal(entries):
    return [{i: x} for i, x in enumerate(entries)]


def scalar(A, X, c):
    return [{i: A.mul(x, c) for i, x in col.items() if x and c} for col in X]


def block(X, Y):
    return X + [{i + len(X): v for i, v in col.items()} for col in Y]


def reflection(A):
    # Only roots and field arithmetic are used here. No projected packet entries.
    N, M = A.N, A.M

    def bracket(n):
        return A.mul(A.root(n * N) - A.root(-n * N), A.inv(A.phase))

    def prod(*args):
        value = ONE
        for b in args:
            value = A.mul(value, b)
        return value

    a = A.root(A.q * (N - 1) - N * N)
    c = A.mul(a, a)
    r = A.root(2 * N)
    d = prod(bracket(N - 1), bracket(N + 1))
    f = A.inv(d)
    divisor = A.inv(prod(bracket(2), bracket(2)))
    D = [c, a]
    W = [ONE, d]
    large = min(N, M) >= 3
    if large:
        D += [-a, -ONE]
        W += [d, 2 * prod(d, bracket(N - 2), bracket(N + 2), divisor)]
    if M >= 4:
        D.append(r)
        W.append(prod(d + ONE, bracket(N - 1), bracket(N + 3), divisor))
    if N >= 4:
        D.append(A.inv(r))
        W.append(prod(d + ONE, bracket(N + 1), bracket(N - 3), divisor))
    assert all(W) and sum(W, ZERO) == prod(d, d)
    assert prod(c, sum((prod(v, w) for v, w in zip(D, W, strict=True)), ZERO)) == d
    assert all(x != y for i, x in enumerate(D) for y in D[i + 1 :])
    n = len(D)

    def columns(rows):
        return [
            {i: v for i, v in enumerate(col) if v} for col in zip(*rows, strict=True)
        ]

    K = [[(ONE if j == 0 else ZERO) - f] for j in range(n)]
    if large:
        for row, t in zip(K, D, strict=True):
            row.append(prod(t - A.inv(t), f))
    # The two rectangular matrices are K^T W and K, stored as sparse columns.
    left = [
        {i: prod(v, W[j]) for i, v in enumerate(row) if v} for j, row in enumerate(K)
    ]
    right = columns(K)
    G = A.compose(left, right)
    if large:
        h = G[0][0]
        k = G[1].get(0, ZERO)
        assert k == G[0].get(1, ZERO)
        l = G[1].get(1, ZERO)
        inv = scalar(A, columns([[l, -k], [-k, h]]), A.inv(prod(h, l) - prod(k, k)))
    else:
        inv = [{0: A.inv(G[0][0])}]
    assert A.compose(G, inv) == A.identity(len(G))
    F = A.identity(n)
    for u, v in zip(F, A.compose(right, inv, left), strict=True):
        A.axpy(u, -2 * ONE, v)
    assert F[0] == dict.fromkeys(range(n), f)
    first = diagonal(D)
    last = first
    if large:
        half = A.inv(2 * ONE)
        odd = columns([[-half, -half, -ONE], [-half, -half, ONE], [-half, half, ZERO]])
        first = block(first, diagonal([a, -a, -ONE]))
        last = block(last, diagonal([-a, a, -ONE]))
        F = block(F, odd)
    middle = A.compose(F, first, F)
    assert A.compose(F, F) == A.identity(len(F))
    assert A.compose(first, middle, first) == scalar(A, F, c)
    assert A.compose(first, middle, first) == A.compose(middle, first, middle)
    assert A.compose(last, middle, last) == A.compose(middle, last, middle)
    return D, d, F, [first, middle, last]


def compare(A):
    D, d, F, ribbon = reflection(A)
    basis, path = A.representation(4, A.vac)
    assert len(basis) == len(F)
    first, middle, last = path
    c, a = D[:2]
    halfturn = scalar(A, A.compose(first, middle, first), A.inv(c))

    def project(X, b, col):
        for v in D:
            if b != v:
                col2 = A.compose(X, [col])[0]
                A.axpy(col2, -v, col)
                col = scalar(A, [col2], A.inv(b - v))[0]
        return col

    # Resolve the even subspace from the first vacuum pairing.
    (zero,) = [i for i, p in enumerate(basis) if p[1][0] == A.vac]
    H = scalar(A, [project(first, b, halfturn[zero]) for b in D], d)
    assert H[0] == {zero: ONE}
    if min(A.N, A.M) >= 3:
        # A mixed theta pairing generates all three odd lines.
        e = next(
            y
            for x in A.identity(len(F))
            if (y := project(first, a, project(last, -a, x)))
        )
        y = A.compose(halfturn, [e])[0]
        H.extend([e] + scalar(A, [project(first, b, y) for b in (-a, -ONE)], -2 * ONE))
    pivots = {}
    for col in H:
        A.append_basis(pivots, col.copy())
    assert len(pivots) == len(F)
    for X, Y in zip(path, ribbon, strict=True):
        assert A.compose(X, H) == A.compose(H, Y)

    def trace(gens, word):
        return A.trace(
            A.compose(
                *[
                    gens[j - 1] if j > 0 else A.power(gens[-j - 1], 2 * A.q - 1)
                    for j in word
                ]
            )
        )

    words = [(1, -2), (1, 2, -3, 2, -1, -1, 3, 2, -3, -2, 1, 3)]
    tests = [trace(ribbon, w) for w in words]
    assert tests == [trace(path, w) for w in words]
    return len(F), A.mul(F[0][0], F[0][0]), *tests


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count = 0
    for n in range(2, 12):
        for m in range(2, 12):
            if gcd(n, m) == 1:
                b = Braids(n, m)
                _, _, F, _ = reflection(b)
                if min(n, m) == 2:
                    r = b.root(4)
                    c = r + b.inv(r)
                    d = c + ONE
                    e = b.mul(c, d) - ONE
                    g = b.inv(b.mul(c, d))
                    connection = [
                        [b.inv(d)] * 3,
                        [ONE, b.mul(c - ONE, b.inv(c)), -b.inv(c)],
                        [b.mul(e, b.inv(d)), -b.mul(e, g), g],
                    ]
                    if len(F) == 2:
                        assert not e
                    assert all(
                        col.get(i, ZERO) == connection[j][i]
                        for j, col in enumerate(F)
                        for i in range(len(F))
                    )
                count += 1
    print("ribbon checks for coprime ranks from 2 through 11", count)
    checked = {}
    for N, M in [
        (2, 3),
        (3, 2),
        (2, 5),
        (3, 4),
        (4, 3),
        (3, 5),
        (4, 5),
        (5, 4),
        (4, 7),
        (5, 6),
    ]:
        check = compare(Braids(N, M))
        print(N, M, "intertwiner rank", check[0], "vacuum overlap", check[1])
        print("word traces", *check[2:], flush=True)
        checked[N, M] = check
        if (M, N) in checked:
            assert checked[M, N] == check
