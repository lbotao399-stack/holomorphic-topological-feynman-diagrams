"""Cyclic degrees six and four in the two-row degree-twelve colour."""

import sys
from itertools import product
from pathlib import Path

import numpy as np
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "type-i" / "exceptional"))
from fourth import roots

P = 1009
PAIR = np.array([64, 32, 12, 2, 4], dtype=np.int64)
X = np.array(
    [
        [1, 0, 469, 192, 247],
        [1, 20, 274, 163, 273],
        [1, 130, 427, 175, 305],
        [1, 159, 463, 369, 462],
        [1, 163, 274, 273, 20],
        [1, 165, 454, 345, 289],
        [1, 175, 427, 305, 130],
        [1, 192, 469, 247, 0],
    ],
    dtype=np.int64,
)


def irrep(n):
    H = np.diag(np.arange(n, -n - 1, -2, dtype=np.int64))
    E = np.diag(np.arange(1, n + 1, dtype=np.int64), 1)
    F = np.diag(np.arange(n, 0, -1, dtype=np.int64), -1)
    assert np.array_equal(E @ F - F @ E, H)
    return H, E, F


def blocks():
    R = roots()
    t = R[:, 0] - R[:, 1]
    alpha = np.array([2, -2, 0, 0, 0, 0, 0, 0], dtype=np.int64)
    tab = []
    for n in range(3):
        highest = R[t == 2 * n]
        assert len(highest) == (126, 56, 1)[n]
        d = np.arange(n + 1, dtype=np.int64)
        tab.append(highest[:, None, :] - d[None, :, None] * alpha)
    assert {tuple(v) for a in tab for b in a for v in b if v.any()} == set(
        map(tuple, R)
    )
    return tab


def omega(a, b, n, m):
    H, E, F = irrep(n)
    K, A, B = irrep(m)
    T = np.kron(H, K) + 2 * (np.kron(E, B) + np.kron(F, A))
    dots = (a @ b.swapaxes(-1, -2)) // 4
    mask = np.any(a, axis=2)[:, :, None] & np.any(b, axis=2)[:, None, :]
    diag = PAIR[2 + dots]
    if n and m:
        c = (diag[:, 0, 0] - diag[:, 0, -1]) * pow(2 * n * m, -1, P) % P
    else:
        c = np.zeros(len(a), dtype=np.int64)
    f = (diag[:, 0, 0] - n * m * c) % P
    out = (
        f[:, None, None] * np.eye(T.shape[0], dtype=np.int64) + c[:, None, None] * T
    ) % P
    test = np.diagonal(out, axis1=1, axis2=2).reshape(diag.shape)
    assert np.array_equal(diag[mask], test[mask])
    return out


def values(tab, x, y, control=False):
    total = 0
    for n, m in product(range(3), repeat=2):
        if n == m == 0 or n == m == 2:
            continue
        a = np.repeat(tab[n], len(tab[m]), axis=0)
        b = np.tile(tab[m], (len(tab[n]), 1, 1))
        ax, bx, ay, by = (v @ z * 505 % P for z in [x, y] for v in [a, b])
        d = (
            (ax[:, :, None] * by[:, None, :] - ay[:, :, None] * bx[:, None, :]) % P
        ).reshape(len(a), -1)
        H, E, F = irrep(n)
        K, A, B = irrep(m)
        h = H if control else E + F
        k = K if control else A + B
        da = ax[:, :, None] * np.eye(n + 1, dtype=np.int64)
        db = bx[:, :, None] * np.eye(m + 1, dtype=np.int64)
        move = np.einsum("ijk,lm->ijlkm", da, k) - np.einsum("ijk,lm->iljmk", db, h)
        move = (move.reshape(len(a), d.shape[1], d.shape[1])) % P
        r = omega(a, b, n, m)
        s = np.zeros_like(r)
        t = np.zeros_like(r)
        for _ in range(6):
            t = (d[:, :, None] * t + move @ s) % P
            s = (d[:, :, None] * s + move @ r) % P
            r = d[:, :, None] * r % P
        total += np.trace(t, axis1=1, axis2=2).sum()
    return int(total) * pow(4, -1, P) % P


def cartan(x, y):
    R = roots()
    norm = PAIR[2 + R @ R.T // 4]
    h = np.array([1, -1] + [0] * 6, dtype=np.int64)
    u, v, w = (R @ z * 505 % P for z in (x, y, h))
    a = (np.outer(u, v) - np.outer(v, u)) % P
    b = (np.outer(u, w) - np.outer(w, u)) % P
    return 15 * int((norm * (a**4 % P) * (b**2 % P)).sum()) * pow(4, -1, P) % P


def main():
    assert __debug__
    tab = blocks()
    y = np.array([0, 0, 0, 0, 0, 1, 469, 0], dtype=np.int64)
    assert sum(y**2) % P == 0 and 2 * sum(y**4) % P == 4
    mat = []
    data = []
    for v in X:
        x = np.pad(v, (0, 3))
        for k in (2, 4, 6):
            assert sum(x**k) % P == 0
        r, s = map(int, x[:2])
        mat.append(
            [8 * (r**k * s ** (6 - k) + s**k * r ** (6 - k)) % P for k in range(4)]
        )
        data.append(values(tab, x, y))
        control = values(tab, x, y, True)
        assert control == cartan(x, y)
        print(*v, data[-1], control)
    M = nmod_mat(mat, P)
    z = nmod_mat(len(data), 1, data, P)
    ans = nmod_mat(mat[:4], P).solve(nmod_mat(4, 1, data[:4], P))
    assert M * ans == z
    L = nmod_mat([[15, 0, -9, -12]], P)
    assert int((L * ans)[0, 0]) == 29
    print("coefficients", *ans.entries())
    print("cyclic 6 4", (L * ans)[0, 0])


if __name__ == "__main__":
    main()
