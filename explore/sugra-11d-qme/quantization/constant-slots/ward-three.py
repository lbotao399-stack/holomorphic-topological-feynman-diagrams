"""Finite-field certificate for the first-row branch of shape (7,4,4)."""

from itertools import permutations
from math import factorial, gcd

import numpy as np
from flint import nmod_mat

n = 15
N = 9009
m = 1710
p = 31
z = 9
e = [0, 1, 2, 4, 8]
assert (
    min(pow(z, i, p) for i in range(n)) == 1
    and len({pow(z, i, p) for i in range(n)}) == n
    and pow(z, n, p) == 1
)


def character(k):
    # Jacobi-Trudi, on 15/k disjoint k-cycles.
    rows = (7, 4, 4)
    s = 0
    for perm in permutations(range(3)):
        row = [rows[i] - i + perm[i] for i in range(3)]
        if min(row) < 0 or any(v % k for v in row):
            continue
        q = factorial(n // k)
        for v in row:
            q //= factorial(v // k)
        s += (-1) ** sum(i > j for a, i in enumerate(perm) for j in perm[a + 1 :]) * q
    return s


assert [character(n // gcd(j, n)) for j in range(n)] == [25025] + [0] * 4 + [20] + [
    0
] * 4 + [20] + [0] * 4
ms = [1671 if j % 3 == 0 else 1667 for j in range(n)]
assert sum(ms) == 25025
# Exact integer dot products, with no intermediate larger than 9009*30*30.
# Matrices for the products are in [0,30], or their negatives.
assert N * (p - 1) ** 2 + 30 < 2**23


def fl(a):
    return nmod_mat(a.astype(int).tolist(), p)


def mod(a):
    return a - np.floor(a / p) * p


def piv(f):
    t, d = f.rref()
    lead = []
    j = 0
    for i in range(d):
        while t[i, j] == 0:
            j += 1
        lead.append(j)
        j += 1
    others = [k for k in range(f.ncols()) if k not in lead]
    return d, lead + others, t


def project():
    P = np.memmap("parts.bin", shape=(n, N, m), dtype=np.uint8, mode="r")
    T = np.memmap("proj.bin", shape=(n, N, m), dtype=np.uint8, mode="w+")
    f = np.array(
        [[pow(z, i * j, p) for j in range(n)] for i in range(n)], dtype=np.float32
    )
    for i in range(0, N, 72):
        u = P[:, i : i + 72]
        x = f @ u.reshape(n, -1).astype(np.float32)
        T[:, i : i + 72] = mod(x).reshape(u.shape)
    del T, P


def rank(A):
    rng = np.random.default_rng(213)
    rng.shuffle(A)
    cols = rng.permutation(A.shape[1])
    for i in range(0, len(A), 256):
        A[i : i + 256, :] = A[i : i + 256, cols]
    o = 0
    K = 256
    while A.shape[1] - o > 860:
        R = A[o:, o:]
        look = min(R.shape[1], 660)
        L, pr, _ = piv(fl(R[:look, :look]))
        if not L:
            break
        A[:, o : o + look] = A[:, o + np.asarray(pr)]
        cols[o : o + look] = cols[o : o + look][pr]
        if L < look:
            d, pv, _ = piv(fl(R[:look, :L].T))
            assert L == d
            R[:look, :] = R[pv, :]
        inv = np.array(fl(R[:L, :L]).inv().tolist(), dtype=int).astype(np.float32)
        upper = R[:L, L:].astype(np.float32)
        for i in range(L, len(R), K):
            Q = R[i : i + K, L:]
            lower = mod(R[i : i + K, :L].astype(np.float32) @ inv)
            Q[:] = mod(Q - lower @ upper)
        R[:L, L:] = mod(inv @ upper)
        R[:L, :L] = np.eye(L, dtype=np.uint8)
        R[L:, :L] = 0
        o += L
    X = A[o:, o:]
    d, pr, t = piv(fl(X))
    X[:] = np.array(t.tolist(), int)[:, pr]
    cols[o:] = cols[o:][pr]
    A[:o, o:] = A[:o, o:][:, pr]
    o += d
    U = np.zeros((A.shape[1], A.shape[1] - o), dtype=np.float32)
    if len(U.T):
        U[o:] = np.eye(len(U.T), dtype=np.float32)
        for j in reversed(range(0, o, 512)):
            b = min(o, j + 512)
            assert np.array_equal(A[j:b, j:b], np.eye(b - j)) or np.array_equal(
                A[j:b, j:b], np.triu(A[j:b, j:b])
            )
            W = mod(-A[j:b, b:].astype(np.float32) @ U[b:])
            if not np.array_equal(A[j:b, j:b], np.eye(b - j)):
                W = mod(
                    np.array(fl(A[j:b, j:b]).inv().tolist(), dtype=int).astype(
                        np.float32
                    )
                    @ W
                )
            U[j:b] = W
        U[cols] = U.copy()
    return o, U


def prepare():
    project()
    T = np.memmap("proj.bin", shape=(n, N, m), dtype=np.uint8, mode="r")
    for j in range(n):
        # Column selection
        d, U = rank(T[j].copy())
        _, non, _ = piv(fl(U.T))
        order = non[m - d :]

        assert d == ms[j]
        B = np.array(T[j, :, order[:d]].T, dtype=np.uint8, order="C")
        B.tofile(f"R{j}.bin")
    del T


def assemble(c):
    A = np.empty((N, sum(ms[j] for j in c)), dtype=np.uint8)
    h = 0
    for j in c:
        B = np.fromfile(f"R{j}.bin", dtype=np.uint8).reshape(N, ms[j])
        A[:, h : h + ms[j]] = B
        h += ms[j]
    return A


def main():
    prepare()
    print("projected cyclic dimensions", ms)
    kernels = []
    section = []
    base_rank = []
    for h in range(n):
        c = [(i + h) % n for i in e]
        A = assemble(c)
        r, U = rank(A)
        del A
        base_rank.append(r)
        kernels.append(U)
        if not len(U.T):
            continue
        assert fl(U.T).rank() == len(U.T)
        i = 0
        columns = []
        for k in c:
            A = np.fromfile(f"R{k}.bin", dtype=np.uint8).reshape(N, ms[k])
            columns.append(mod(A.astype(np.float32) @ U[i : i + ms[k]]))
            i += ms[k]
        assert not mod(sum(columns)).any()
        section.append((h, columns))
    print("cyclic nullities", [len(U.T) for U in kernels])
    nullity = sum(len(U.T) for U in kernels)
    assert nullity == 12 and sum(base_rank) == 125113
    coeff = np.array(
        [
            [25, 2, 5, 7, 5],
            [24, 26, 18, 1, 2],
            [10, 13, 19, 14, 8],
            [4, 21, 22, 1, 3],
            [14, 12, 27, 16, 13],
            [13, 20, 18, 5, 22],
            [23, 29, 24, 8, 9],
            [20, 20, 21, 26, 9],
            [29, 0, 2, 30, 29],
            [9, 4, 9, 1, 27],
            [20, 18, 7, 14, 5],
            [23, 14, 0, 7, 21],
            [16, 11, 7, 2, 18],
            [20, 16, 28, 28, 6],
            [18, 19, 7, 9, 15],
        ],
        dtype=np.float32,
    )
    tests = []
    for j in range(4):
        A = assemble([(i + j) % n for i in e])
        B = np.hstack(
            [
                mod(sum(v * T for v, T in zip(coeff[(j - h) % n], columns)))
                for h, columns in section
            ]
        ).astype(np.uint8)
        assert B.shape == (N, nullity)
        M = np.hstack([A, B])
        r, U = rank(M.copy())
        assert not mod(M.astype(np.float32) @ U).any()
        del M
        # Projection of the augmented nullspace to its last twelve coordinates
        # is the kernel after passage to this cokernel.
        T = U[A.shape[1] :].T
        d, pr, pivots = piv(fl(T))
        assert d == nullity + base_rank[j] - r
        other = pr[d:]
        x = np.zeros((len(other), nullity), dtype=int)
        x[:, other] = np.eye(len(other), dtype=int)
        x[:, pr[:d]] = (-np.array(pivots.tolist(), dtype=int)[:d, other].T) % p
        assert fl(x) * fl(T.T) == nmod_mat(len(x), len(T), p)
        tests.append(x)
        total = fl(np.vstack(tests)).rank()
        print("target", j, "rank", r - base_rank[j], "cumulative", total)
        assert total == [8, 10, 11, 12][j]
    print("generic rank", sum(base_rank) + total, "of", 5 * sum(ms))


if __name__ == "__main__":
    main()
