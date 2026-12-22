"""Doubled cubic shear on traceless slots of shape (6,6,6) and (6,6,5)."""

from fractions import Fraction
from itertools import product
from math import prod

import numpy as np
from flint import nmod_mat

p = 1009
weights = [1, 2, 3, 4, 5, 6]
unit = next(i for i in range(p) if (i * i + 1) % p == 0)


def plane(a, b, c, reverse):
    skew = np.array([[0, a, b], [-a, 0, c], [-b, -c, 0]], dtype=np.int64)
    eye = np.eye(3, dtype=np.int64)
    w = np.hstack((eye + skew, (eye - skew) * unit)) % p
    if reverse:
        w[:, 0] *= -1
    assert not (w @ w.T % p).any()
    return w.T


def tests(rows):
    k = 337

    def get():
        nonlocal k
        k = (k * 16807) % 2147483647
        return k % p

    return np.array([[get() for j in range(6)] for i in range(rows)], dtype=np.int64)


basis = np.array(
    [
        plane(a, b, c, rev)
        for rev in [0, 1]
        for a, b, c in product(range(13), repeat=3)
        if a + b + c <= 12
    ]
)


def pure(x, last):
    t1 = np.einsum("ij,bjk->ibk", x[0::2], basis) % p
    t2 = np.einsum("ij,bjk->ibk", x[1::2], basis) % p
    cof = np.cross(t1, t2) % p
    first = 0
    second = 0
    for i, z in enumerate(weights):
        det = np.einsum("ibk,bk->ib", cof, basis[:, i]) % p
        first += z * det**3
        if last == 5:
            minor = np.cross(basis[None, :, i], t1) % p
            second += z * det[:, :, None] ** 2 * minor
    if last == 6:
        return (first % p) ** 2 % p
    return ((first % p)[:, :, None] * (second % p) % p).reshape((len(x) // 2, -1))


def det(a, b, c):
    return np.einsum("...i,...i->...", a, np.cross(b, c)) % p


def mixed(x, y, z, last):
    r = x @ basis % p
    s = y @ basis % p
    t = z @ basis % p
    a = det(r, s, t)
    minor0 = np.cross(r, s) % p
    ans = 0
    for i, j in product(range(6), repeat=2):
        b = det(basis[:, i], s, t)
        if last == 6:
            c = det(r, basis[:, j], t)
            h = det(basis[:, i], basis[:, j], t)
            bc = b * c % p
            ah = a * h % p
            terms = bc**3 + 9 * bc**2 * ah + 9 * bc * ah**2 + ah**3
        else:
            c = det(r, s, basis[:, j])
            h = det(basis[:, i], s, basis[:, j])
            minor1 = np.cross(basis[:, i], s) % p
            c0 = (3 * b**2 * c**2 * h + 6 * a * b * c * h**2 + a**2 * h**3) % p
            c1 = (b**2 * c**3 + 6 * a * b * c**2 * h + 3 * a**2 * c * h**2) % p
            terms = minor0 * c0[:, None] + minor1 * c1[:, None]
        ans += weights[i] * weights[j] * terms
    return (ans % p).reshape(-1)


def dimension(last):
    shift = (2, 1, 0)
    highest = (8, 7, last)
    return 2 * prod(
        Fraction(highest[i] ** 2 - highest[j] ** 2, shift[i] ** 2 - shift[j] ** 2)
        for i, j in ((0, 1), (0, 2), (1, 2))
    )


if __name__ == "__main__":
    for last, rows, more in ((6, 940, 10), (5, 2400, 20)):
        x = tests(2 * rows)
        blocks = [pure(x[i : i + 160], last) for i in range(0, len(x), 160)]
        extra = [mixed(*xyz, last) for xyz in tests(3 * more).reshape(-1, 3, 6)]
        matrix = np.vstack(blocks + extra)
        rank = nmod_mat(matrix.tolist(), p).rank()
        assert rank == dimension(last)
        print(
            (6, 6, last),
            "rows",
            matrix.shape[0],
            "columns",
            matrix.shape[1],
            "rank",
            rank,
        )
