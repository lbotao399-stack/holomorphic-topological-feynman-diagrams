"""All-size counts, real-liftable modular stresses, and exact pole tests."""

from hashlib import sha256
from itertools import combinations
from math import comb
import json
import numpy as np
from rooted_rigidity import mat, pieces, separators, P
import tri


def coefficients(n):
    # Explicit integer series reversion via z=x(1-z)^(-2).
    def mul(a, b):
        return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(n + 1)]

    def inv(a):
        assert a[0] == 1
        b = [1]
        for i in range(1, n + 1):
            b.append(-sum(a[j] * b[i - j] for j in range(1, i + 1)))
        return b

    def sub(a, b):
        return [i - j for i, j in zip(a, b)]

    one = [1] + [0] * n
    z = [0] + [comb(3 * i - 2, i - 1) // i for i in range(1, n + 1)]
    plus = [1] + z[1:]
    D = mul(sub(one, z), mul(plus, plus))
    E = sub(one, inv(D))
    # 1/H = z(1-z) / ((1+z)^2 (D-1)).
    den = mul(mul(plus, plus), D[1:] + [0])
    invH = mul(mul(z[1:] + [0], sub(one, z)), inv(den))
    T = [(2 * i + 1) * a for i, a in enumerate(E)]
    J = mul(sub(T, sub(one, invH)), inv(sub(one, T)))
    J = [3 * i for i in J]
    C = mul(z, inv(sub(one, z)))
    assert C[1:] == [comb(3 * i, i) // (2 * i + 1) for i in range(1, n + 1)]
    corner = mul([a if i % 2 == 0 else 0 for i, a in enumerate(J)], E)
    return (
        E,
        J,
        [
            [i, i * E[i], C[i] - i * E[i], corner[i], C[i] + corner[i]]
            for i in range(1, n + 1, 2)
        ],
    )


def kernel(A):
    basis, d = mat(A).nullspace()
    return np.array(basis.tolist(), np.int64)[:, :d]


def inv(A):
    return np.array(mat(A).inv().tolist(), np.int64)


def evaluate(T, b, key):
    E = tri.diags(T)
    i, j = np.array(E).T
    n = b + 3
    D = n - 4
    h = sha256(key.encode())

    def vector(d):
        v = []
        for _ in range(d):
            h.update(b".")
            v.append(int.from_bytes(h.digest()[:4], "little") % P)
        return np.array(v, dtype=np.int64)

    G = np.zeros((n, D), np.int64)
    for l in range(n):
        outside = [x for x in range(l) if (x, l) not in E and l >= 3]
        W = kernel(G[outside]) if outside else np.eye(D, dtype=np.int64)
        assert W.shape[1] == D - len(outside) > 0
        G[l] = W @ vector(W.shape[1]) % P
    assert all(mat(G[list(I)]).det() for I in combinations(range(n), D))
    Z = kernel(G.T)
    assert Z.shape == (n, 4)
    proj = Z @ vector(4) % P
    assert proj.all()
    A = Z * np.array([pow(int(s), -1, P) for s in proj], np.int64)[:, None] % P
    A = A @ inv(A[:4]) % P
    assert np.all(A.sum(axis=1) % P == 1)
    Y = A[:, 1:3]
    v = A[:, 3]
    # General planar change sending vertex 3 away from vertex 0.
    Y = (Y + v[:, None] * vector(2)) % P
    assert all(
        mat(np.column_stack((np.ones(3, np.int64), Y[list(I)]))).det()
        for I in combinations(range(n), 3)
    )
    G = G * proj[:, None] % P
    L = G @ G.T % P
    assert not (L @ A % P).any()
    assert all(not L[x, y] for y in range(3, n) for x in range(y) if (x, y) not in E)
    w = (-L[i, j]) % P
    inc = np.eye(n, dtype=np.int64)[3:]
    C = inc[:, i] - inc[:, j]
    assert np.array_equal((C * w) @ C.T % P, L[3:, 3:])
    B = np.vstack([C * (Y[i, k] - Y[j, k]) for k in range(2)]) % P
    B3 = np.vstack([B, C * (v[i] - v[j])]) % P
    assert mat(B3).rank() == 3 * b - 1 and not (B3 @ w % P).any()
    assert w[0]
    X = np.vstack((B, np.eye(1, len(E), dtype=np.int64)))
    basis = kernel(X)
    assert basis.shape == (len(E), b - 1)
    W = (C * (v[i] - v[j])) @ basis % P
    assert mat(W).rank() == b - 1
    # Last column of each determinant is the appropriate corner's incident weights.
    corners = []
    for corner in range(3):
        val = int(mat(np.column_stack((W, L[3:, corner]))).det())
        assert val
        corners.append(val)
    roots = []
    for r in range(3, n):
        other = [u - 3 for u in range(3, n) if u != r]
        assert mat(L[np.ix_([u + 3 for u in other], [u + 3 for u in other])]).det()
        N = {t[(t.index(r) + 1) % 3]: t[(t.index(r) + 2) % 3] for t in T if r in t}
        U = -W[other] * pow(int(v[r]), -1, P) % P
        assert mat(U).det()
        star = [min(N)]
        while len(star) < len(N):
            star.append(N[star[-1]])
        assert len(set(star)) == len(star) and N[star[-1]] == star[0]
        ix = [E.index(tri.chord((r, z))) for z in star]
        incs = Y[star] - Y[r]
        S = (
            np.triu(
                np.outer(incs[:, 0], incs[:, 1]) - np.outer(incs[:, 1], incs[:, 0]), 1
            )
            % P
        )
        area = int((w[ix] @ S % P) @ w[ix]) % P
        assert area
        derivative = w[ix] @ (S + S.T) % P @ basis[ix] % P
        dp = -((C[other] * C[r - 3]) @ basis) % P
        p = -L[3:, r][other]
        V = (area * dp - np.outer(p, derivative) % P * ((P + 1) // 2)) % P
        trace = int(np.trace(inv(U) @ V)) % P
        assert trace and (6 * area + trace) % P
        roots.append([r, int(mat(U).det()), area, trace])
    return [corners, roots]


def main():
    E, J, counts = coefficients(32)
    assert [r[-1] for r in counts[:4]] == [1, 21, 471, 13332]
    groups = []
    terminal = [0] * 8
    for b in range(1, 8):
        checks = 0
        digest = sha256()
        trials = {}
        for r, raw in enumerate(pieces(3, b)):
            T = [tuple(raw[i : i + 3]) for i in range(0, len(raw), 3)]
            if separators(T):
                continue
            checks += 1
            terminal[b] += sum(i >= 3 for t in T for i in t)
            if b == 1:
                continue
            for a in range(10):
                try:
                    values = evaluate(T, b, f"{b}/{r}/{a}")
                except (AssertionError, ZeroDivisionError):
                    continue
                trials[a] = trials.get(a, 0) + 1
                digest.update(json.dumps([r, a, values]).encode())
                break
            else:
                raise ValueError((r, b))
        assert checks == E[b] and J[b] == terminal[b] + sum(
            (2 * i + 1) * E[i] * J[b - i] for i in range(1, b)
        )
        groups.append([b, checks, terminal[b], trials, digest.hexdigest()])
    print(json.dumps(dict(census=counts, tests=groups), indent=2))


if __name__ == "__main__":
    main()
