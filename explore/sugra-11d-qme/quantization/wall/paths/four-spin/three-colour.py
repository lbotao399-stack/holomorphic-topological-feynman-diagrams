"""Actual Cartan detections of six-spinor marks at one through five skew jets."""

from functools import cache
from itertools import combinations, product

import numpy as np
from flint import fmpz_mat, nmod_mat

assert __debug__
S = (0, 63, 120, 135, 192, 255)
momenta = (1, 0, -1, 0, 0, 0)
axes = np.array(
    [
        (1, -1, 0, 0, 0, 0, 0, 0),
        (1, 0, -1, 0, 0, 0, 0, 0),
        (0, 0, 0, 1, -1, 0, 0, 0),
        (0, 0, 0, 1, 0, -1, 0, 0),
        (1, 0, 0, -1, 0, 0, 1, -1),
    ],
    dtype=np.int64,
)
diagonals = np.concatenate((axes, -axes), axis=1)


def gamma(x, i):
    m = 1 << (i % 8)
    if bool(x & m) != (i >= 8):
        return 0, 0
    return x ^ m, (-1) ** ((x & (m - 1)).bit_count())


def pair(x, y):
    if x ^ y != 255:
        return 0
    return (-1) ** sum(i for i in range(8) if x & (1 << i))


def weight(x):
    return tuple(2 * ((x >> i) & 1) - 1 for i in range(8))


def generator(i, j):
    q = np.zeros((16, 16), dtype=np.int64)
    q[i, j ^ 8] = 1
    q[j, i ^ 8] = -1
    return q


@cache
def bracket(x, y):
    if x ^ y == 255:
        return sum(k * generator(i, 8 + i) for i, k in enumerate(weight(x))) * pair(
            x, y
        )
    q = np.zeros((16, 16), dtype=np.int64)
    if (x ^ y).bit_count() == 6:
        i, j = [
            k + 8 * int(not x & (1 << k)) for k in range(8) if not (x ^ y) & (1 << k)
        ]
        u, a = gamma(x, j ^ 8)
        v, b = gamma(u, i ^ 8)
        t = -2 * a * b * pair(v, y)
        assert t != 0
        q = t * generator(i, j)
    return q


def pairings(x):
    if not x:
        yield 1, ()
    for i in range(1, len(x)):
        for sign, w in pairings(x[1:i] + x[i + 1 :]):
            yield (-1) ** (i - 1) * sign, ((x[0], x[i]),) + w


def mark(k):
    P = np.zeros(16, dtype=np.int64)
    EB = np.zeros((16, 16), dtype=np.int64)
    for c, r in pairings(tuple(range(6))):
        X = [bracket(S[i], S[j]) for i, j in r]
        for z in X:
            assert all(np.array_equal(g[:, None] * z, z * g) for g in diagonals)
        for i in range(3):
            u, v, w = X[i - 2], X[i - 1], X[i]
            P += c * np.diag((u @ v + v @ u) @ w)
            EB += (
                c
                * (sum(momenta[j] for j in r[i])) ** k
                * np.outer(np.diag(u @ v + v @ u), np.diag(w))
            )
    return P, EB


def split_two(x):
    for pos in combinations(range(len(x)), 2):
        yield (
            tuple(x[i] for i in pos),
            tuple(z for i, z in enumerate(x) if i not in pos),
        )


def split_one(x):
    for i, z in enumerate(x):
        yield (z,), x[:i] + x[i + 1 :]


def verify_generators():
    assert all(x.bit_count() % 2 == 0 for x in S)
    for x, y in product(S, repeat=2):
        assert not np.any(axes @ weight(x))
        assert not np.any(bracket(x, y) + bracket(y, x))

        def element(i, j, x=x, y=y):
            u, a = gamma(x, j)
            v, b = gamma(u, i)
            return a * b * pair(v, y)

        for i, j in combinations(range(16), 2):
            assert np.trace(bracket(x, y) @ generator(i, j)) == 2 * (
                element(i, j) - element(j, i)
            )
    assert sum(momenta) == 0
    assert fmpz_mat((axes @ axes.T).tolist()).rank() == 5
    print("bracket entries", 36 * 120)


def check(q):
    X = tuple(range(q))
    U = np.array(list(product(range(5), repeat=q)), dtype=np.int64)

    def values(x):
        return diagonals[U[:, x]].prod(axis=1)

    def closure(a, b):
        # Constant trace on a, arbitrary multilinear coefficient on b.
        A = np.zeros((5 ** len(b), len(U)), dtype=np.int64)
        digit = U[:, b] @ (5 ** np.arange(len(b), dtype=np.int64))
        A[digit, np.arange(len(U))] = values(a).sum(axis=1)
        return A

    rows = []
    for a, b in split_two(X):
        rows.extend(closure(a, b))
    if q == 5:
        for b, a in split_one(X):
            rows.extend(closure(a, b))

    bound = {1: 0, 3: 15, 5: 1200}[q]
    for k in (0,) if q != 5 else (0, 1, 2):
        P, EB = mark(k)
        assert np.max(abs(P)) <= 720 and np.max(abs(EB)) <= 720
        tests = [values(X) @ P]
        if q == 5:
            tests.extend(
                ((values(a) @ EB) * values(b)).sum(axis=1) for a, b in split_two(X)
            )
        A = nmod_mat((np.array(rows + tests) % 1009).tolist(), 1009)
        rank = A.rank()
        assert rank == bound + len(tests)
        print("skew", q, "order", k, "closure bound", bound, "rank", rank)


if __name__ == "__main__":
    verify_generators()
    for q in (1, 3, 5):
        check(q)
