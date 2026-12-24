"""Rank-two vertical waves and the two Hamiltonian restrictions."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement

import numpy as np
from flint import nmod_mat

parser = ArgumentParser()
parser.add_argument("--prime", type=int, choices=[1009, 1013], default=1009)
P = parser.parse_args().prime


def prod_legs(T, U):
    return (T[:, :, None] * U[:, None, :]).reshape(len(T), -1) % P


def dot(A, B):
    return (A * B).sum(-1)


def sym(T, U):
    a = T[:, :, None] * U[:, None, :]
    return ((a + a.transpose(0, 2, 1))[:, *np.triu_indices(a.shape[1])]) % P


def first(T, U):
    return prod_legs(T, U)[:, :8]


def second(T, U):
    return (
        np.stack(
            [
                T[:, i] * T[:, j] * U[:, k]
                for i, j in combinations_with_replacement(range(3), 2)
                for k in range(3)
                if (j, k) != (2, 2)
            ],
            axis=-1,
        )
        % P
    )


def lagrange(d, n=25):
    M = nmod_mat([[pow(i, j, P) for j in range(n)] for i in range(n)], P).inv()
    return [int(M[d, j]) for j in range(n)]


def eval_rows(x, y, u, a=None, interpolation=25):
    # Use three soft waves for P and two for the one-Hamiltonian equation.
    # Hard momenta are e1,e2,e3,-(1,1,1)-t*sum(y).  After merging a
    # wave into a hard slot, restore the first three to the identity.
    # A soft covector in the new basis is stored times the determinant.
    # The powers below remove precisely these extra determinants.

    active = a is None
    length = 3 if active else 2
    n = len(x)
    total = y[:, :length].sum(axis=1)
    if not active:
        adj = -(a[:, :, None] * y[:, :2]).sum(axis=1)
    width = 2496 if active else 176
    out = np.zeros((n, width), dtype=np.int64)
    for t, scalar in enumerate(lagrange(4 if active else 2, interpolation)):
        if not scalar:
            continue
        H = x.copy()
        H[:, 3, :] *= 1 + t * total[:, 2, None]
        H[:, 3, 2] -= t * dot(total, x[:, 3])
        H %= P
        for h in range(4 if active else 5):
            for j in range(length if h < 4 else 1):
                if h < 4:
                    sp = y[:, j]
                    v = u[:, j]
                    w = H.copy()
                    amp = v[:, h] if h < 3 else -(v * (1 + t * total)).sum(-1)
                    new = (
                        amp[:, None] * H[:, h, :] - t * dot(sp, H[:, h, :])[:, None] * v
                    ) % P
                    w[:, h, :] = new
                    d = (1 + t * sp[:, h]) % P if h < 3 else np.ones(n, dtype=np.int64)
                    if h < 3:
                        w[:, :, h] = (w[:, :, h] + t * dot(sp[:, None, :], w)) % P

                    def convert(k, h=h, d=d, t=t, sp=sp):
                        g = y[:, k]
                        f = u[:, k].copy()
                        G = (
                            t * g
                            if h >= 3
                            else t * (d[:, None] * g - t * g[:, h, None] * sp)
                        )
                        if h < 3:
                            f[:, h] += t * dot(f, sp)
                        return (G % P, f % P)

                    if active:
                        c = 1 + t * total[:, h] if h < 3 else np.ones(n, dtype=np.int64)
                        g1, h1 = convert((j + 1) % 3)
                        g2, h2 = convert((j + 2) % 3)
                        A = first(g1, h1)
                        B = first(g2, h2)
                        R = sym(A, B)
                        S = (
                            prod_legs(second(g1, h1), B) + prod_legs(second(g2, h2), A)
                        ) % P
                        powers = (9, 8)
                    else:
                        c = (a[:, j] - (t * adj[:, h] if h < 3 else 0)) ** 2 * (-1) ** (
                            j + 1
                        )
                        g1, h1 = convert(1 - j)
                        R = h1
                        S = first(g1, h1)
                        powers = (10, 9)
                else:
                    w = H.copy()
                    c = -((a[:, 0] - a[:, 1]) ** 2)
                    d = np.ones(n, dtype=int)
                    v = (
                        t
                        * (
                            dot(y[:, 1], u[:, 0])[:, None] * u[:, 1]
                            - dot(y[:, 0], u[:, 1])[:, None] * u[:, 0]
                        )
                        % P
                    )
                    R = v
                    S = first(t * total, v)
                    powers = (10, 9)
                L = np.ones((n, 1), dtype=int)
                for i in range(4):
                    L = prod_legs(L, np.delete(w[:, i, :], min(i, 2), axis=1))
                D = [np.ones(n, dtype=int)]
                for _ in range(10):
                    D.append(D[-1] * d % P)
                Q = (
                    np.hstack((R * D[powers[0]][:, None], S * D[powers[1]][:, None]))
                    % P
                )
                out += prod_legs(Q, L) * (scalar * (c % P) % P)[:, None]
    return out % P


p = P

E = np.eye(3, dtype=int)
gens = [np.outer(E[i], E[j]) for i in range(3) for j in range(3) if i != j] + [
    np.diag(E[i] - E[2]) for i in range(2)
]


def coords(g):
    return [g[i, j] for i in range(3) for j in range(3) if i != j] + [g[0, 0], g[1, 1]]


def fl(A):
    return nmod_mat((A % p).tolist(), p)


def build(Q, dQ, mark=0):
    # Return A for the equations on values and first derivatives, and
    # the derivative of A itself along the coordinate displacement dQ.
    # Hard polarizations have two freely chosen entries in each slot.

    m = len(Q) + 4
    z = np.vstack((E, Q, -1 - Q.sum(axis=0)))
    dz = np.vstack((np.zeros_like(E), dQ, -dQ.sum(axis=0)))
    N = 2**m
    M = len(Q) * 3
    f = 8 if mark else 1
    pows = (
        list(combinations_with_replacement(range(8), 2))
        if mark
        else [(j, 0) for j in range(8)]
    )
    R = len(Q) * len(pows)
    A = np.zeros((R, N, 1 + M, f, N), dtype=np.int64)
    D = np.zeros_like(A)
    U = []
    for i in range(m):
        idx = [j for j in range(3) if j != (i if i < 3 else 2)]
        T = E[idx, :]
        x = T.T.copy()
        dx = np.zeros_like(x)
        if i >= 3:
            inv = pow(int(z[i, 2]), -1, p)
            x[2, :] = -z[i, :2] * inv % p
            dx[2, :] = -(dz[i] @ x) * inv % p
        assert not any((z[i] @ x) % p)
        assert not any((dz[i] @ x + z[i] @ dx) % p)
        U.append((T, x, dx))

    def slot(j, L):
        return np.kron(
            np.eye(2**j, dtype=np.int64),
            np.kron(L.T, np.eye(2 ** (m - j - 1), dtype=np.int64)),
        )

    eye = np.eye(N, dtype=int)
    for k in range(len(Q)):
        v = np.zeros(m, dtype=int)
        dv = v.copy()
        v[:3] = -Q[k]
        dv[:3] = -dQ[k]
        v[3 + k] = 1
        for ij, (left, right) in enumerate(pows):
            row = ij + k * len(pows)
            for j, b in (
                [(left, right), (right, left)]
                if mark and left != right
                else [(left, right)]
            ):
                g = gens[j]
                F = v[:3, None] * g
                dF = dv[:3, None] * g
                A[row, :, 0, b, :] += 11 * F.trace() * eye
                D[row, :, 0, b, :] += 11 * dF.trace() * eye
                for i, (T, x, dx) in enumerate(U):
                    G = F - v[i] * g
                    dG = dF - dv[i] * g
                    B = T @ G @ x
                    dB = T @ (dG @ x + G @ dx)
                    A[row, :, 0, b, :] += slot(i, B)
                    D[row, :, 0, b, :] += slot(i, dB)
                    if i >= 3 and i < m - 1:
                        for s in range(3):
                            A[row, :, 1 + (i - 3) * 3 + s, b, :] -= (z[i] @ G)[s] * eye
                            D[row, :, 1 + (i - 3) * 3 + s, b, :] -= (
                                dz[i] @ G + z[i] @ dG
                            )[s] * eye
                if mark:
                    H = gens[b]
                    for a, w in enumerate(coords(F @ H - H @ F)):
                        A[row, :, 0, a, :] += w * eye
                    for a, w in enumerate(coords(dF @ H - H @ dF)):
                        D[row, :, 0, a, :] += w * eye
    return tuple(x.reshape(R * N, 1 + M, f * N) % p for x in (A, D))


def solve(Q, mark):
    Q = np.array(Q, dtype=int)
    M = Q.size
    A, _ = build(Q, 0 * Q, mark)
    H, _, U = A.shape
    B = A.reshape(H, -1)
    r = fl(B).rank()
    print("first jets", B.shape, r, flush=True)
    assert r == (896 if mark else B.shape[1])
    if not mark:
        return
    dy = [(i,) for i in range(M)]
    d2y = list(combinations_with_replacement(range(M), 2))
    jets = [()] + dy + d2y
    C = np.zeros((1 + M, H, len(jets), U), dtype=int)
    C[0, :, : 1 + M, :] = A
    for h in range(M):
        dQ = np.zeros_like(Q)
        dQ.flat[h] = 1
        _, D = build(Q, dQ, mark)
        C[1 + h, :, : 1 + M, :] = D
        for i, J in enumerate([()] + dy):
            C[1 + h, :, jets.index(tuple(sorted(J + (h,)))), :] += A[:, i, :]
    C = C.reshape((1 + M) * H, -1)
    r = fl(C).rank()
    print("second jets", C.shape, r, flush=True)
    assert r == C.shape[1]


def two_hamiltonians(k):
    rng = np.random.default_rng(k)
    z = rng.integers(-4, 5, size=(5, 3))
    z[4] = -z[:4].sum(0)
    x = np.cross(z, rng.integers(-4, 5, size=(5, 3)))
    result = np.zeros(16, dtype=int)
    for i in range(5):
        for j in range(i + 1, 5):
            S = z.copy()
            X = x.copy()
            S[i] += z[j]
            X[i] = (z[j] @ x[i]) * x[j] - (z[i] @ x[j]) * x[i]
            S = np.delete(S, j, axis=0)
            X = np.delete(X, j, axis=0)
            det = S[0] @ np.cross(S[1], S[2])
            v = (S[:3] @ X.T).T
            a = np.array([1])
            for idx in range(4):
                a = np.kron(a, np.delete(v[idx], min(idx, 2))) % p
            result += pow(int(det), 12, p) * a * (-1) ** j
    return result % p


def inputs(m, rng):
    def rand(*shape):
        return rng.integers(-4, 5, size=(m, *shape), dtype=np.int64)

    y = rand(3, 3)
    u = np.cross(y, rand(3, 3))
    x = rand(4, 3)
    x[:, [0, 1, 2], [0, 1, 2]] = 0
    x[:, 3, 2] = -x[:, 3, :2].sum(axis=-1)
    return x, y, u


def test_soft(plane):
    rng = np.random.default_rng(137)
    matrices = []
    for _ in range(2 if plane else 28):
        x, y, u = inputs(100, rng)
        a = rng.integers(-5, 6, size=(100, 2)) if plane else None
        matrices.append(eval_rows(x, y, u, a))
    A = np.vstack(matrices)
    r = fl(A).rank()
    print("soft", int(plane), A.shape, r, flush=True)
    assert r == A.shape[1]


if __name__ == "__main__":
    test_soft(False)
    solve([[2, 3, 7]], 1)
    solve([[2, 3, 7], [-3, 9, 6]], 0)
    test_soft(True)
    solve([[2, 3, 7]], 0)
    A = np.array([two_hamiltonians(k) for k in range(60)])
    r = fl(A).rank()
    print("two Hamiltonians", A.shape, r)
    assert r == 16
