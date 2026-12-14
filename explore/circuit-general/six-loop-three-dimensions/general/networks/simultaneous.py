"""Full current-volume tests on 19 and 49 edges, plus the ten rescalings."""

import json
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from functools import cache
from math import prod

import numpy as np
from flint import nmod_mat

P = 1000003
EDGES = list(combinations(range(5), 2))
H = 3


def mat(M):
    return nmod_mat(np.asarray(M).tolist(), P)


def array(M):
    return np.array(M.tolist(), dtype=np.int64)


def inv(M):
    return array(mat(M).inv())


def divide(a, b):
    return (int(a) * pow(int(b), -1, P)) % P


def diag(v):
    return np.diag(np.array(v, dtype=np.int64) % P)


def det(M):
    return int(mat(M).det())


@cache
def weights(m, j):
    # Sample at 1 ... m+1, use the jth row of the inverse Vandermonde.
    V = np.array([[pow(k, i, P) for i in range(m + 1)] for k in range(1, m + 2)])
    return inv(V)[: j + 1, :]


def incidence(n, E):
    M = np.zeros((len(E), n), dtype=np.int64)
    for k, (i, j) in enumerate(E):
        M[k, i] = 1
        M[k, j] = -1
    return M[:, :-1]


def cycles(B):
    # Unimodular cycle rows, cotree entries identity.
    tree = []
    cotree = []
    for k in range(len(B)):
        trial = tree + [k]
        if mat(B[trial]).rank() == len(trial):
            tree.append(k)
        else:
            cotree.append(k)
    assert len(tree) == B.shape[1] and det(B[tree]) in (1, P - 1)
    C = np.zeros((len(cotree), len(B)), dtype=np.int64)
    C[:, cotree] = np.eye(len(cotree), dtype=np.int64)
    C[:, tree] = -B[cotree] @ inv(B[tree]) % P
    C[C > P // 2] -= P
    assert not np.any(C @ B)
    return C


def jacobian(Y, C):
    return (Y.T[:, None, :] * C[None, :, :]).reshape(-1, len(Y))


def raw(E, R, S, marked, junctions):
    """Polynomial in t multiplying every internal source, before fraction integration."""
    assert np.all(np.sum(S, axis=0) % P == 0)
    B = incidence(len(S), E)
    C = cycles(B)
    n = len(C)
    assert n * H + 1 == len(E)
    D = diag([divide(1, t) for t in R])
    U = det(C @ diag(R) @ C.T)
    L = B.T @ D @ B
    assert U == det(L) * prod(R) % P
    Y = D @ B @ inv(L) % P @ S[:-1] % P
    assert not np.any((B.T @ Y - S[:-1]) % P)
    assert not np.any(C @ diag(R) @ Y % P)
    A = jacobian(Y[:, :3], C)
    T = jacobian(Y[:, 3:], C)
    degree = 3 * n + len(marked)
    values = []
    for z in range(1, degree + 2):
        v = det((A + z * T)[:, 1:])
        for k, i in marked:
            v = v * int(Y[k, i] + z * Y[k, i + 3]) % P
        values.append(v)
    coefficients = weights(degree, junctions) @ np.array(values) % P
    assert not coefficients[:-1].any()
    return divide(coefficients[-1], R[0] * U**H), Y[:, :3], degree + 1


def generate(n):
    # Rational unimodular frame with distinct rows and deterministic parameters.
    t = n + 1
    F = np.array([[1, 0, t], [t, 1, 0], [0, 0, 1]], dtype=np.int64)
    F[2] += ((n % 11) + 2) * F[1]
    F[1] += ((n % 5) - 3) * F[0]
    assert det(F) == 1
    return F


def cross(v, w):
    return np.cross(v, w) % P


def chart(L, seed):
    R = [1] + [j * j + seed + 1 for j in range(1, 10)]
    rho = [divide((seed + 2 * j) % 19 + 1, (seed + 2 * j) % 19 + 3) for j in range(10)]
    branches = [(2, 2), (2, 3), (3, 3)]
    frames = [generate(1 + j + seed * 11) for j in range(10)]
    S = np.array(
        [[1 + i + seed, (2 + i + seed) ** 2, (3 + i + seed) ** 3] for i in range(5)],
        dtype=np.int64,
    )
    S[-1] = -S[:-1].sum(axis=0)
    directions = [cross(f[1], f[2]) for f in frames]
    B = incidence(5, EDGES)
    D = diag([divide(1, t) for t in R])
    L0 = B.T @ D @ B
    Y = D @ B @ inv(L0) % P @ S[:-1] % P
    readings = [
        [(h + j + seed) % 3 for h in range((j + seed) % 3 + 1)] for j in range(10)
    ]

    def build(child):
        E = []
        Z = []
        V = [np.r_[s, np.zeros(3, dtype=np.int64)] for s in S]
        marked = []
        jac = 1
        factor = 1
        slots = []
        for j, (u, v) in enumerate(EDGES):
            d = L[j]
            F = frames[j]
            if child:
                a, b = branches[d - 1]
                p = rho[j]
                specs = [(a, p, F[1:a]), (b, (1 - p) % P, F[4 - b :])]
                jac = jac * divide(R[j], p**2 * (1 - p) ** 2) % P
                factor = (
                    factor
                    * pow(p, 3 - a, P)
                    * pow(1 - p, 3 - b, P)
                    * int(directions[j] @ Y[j])
                    % P
                )
            else:
                fixed = [F[1]] * (d >= 2) + [F[2]] * (d == 3)
                # For a=2,b=3 their intersection is slot one.
                specs = [(d, 1, fixed)]
            local = []
            for count, share, source in specs:
                assert len(source) == count - 1
                total = divide(R[j], share)
                jac = jac * pow(total, count - 1, P) % P
                vertices = [u]
                for h in source:
                    vertices.append(len(V))
                    V.append(np.r_[np.zeros(3, dtype=np.int64), h])
                    V[v][3:] -= h
                vertices.append(v)
                for k in range(count):
                    local.append((len(E), share))
                    E.append((vertices[k], vertices[k + 1]))
                    Z.append(divide(total, count))
            if child:
                for k, i in enumerate(readings[j]):
                    e, p = local[(seed + j + 2 * k) % len(local)]
                    marked.append((e, i))
                    factor = factor * p % P
            slots.append(local)
        assert len(E) == (49 if child else 19)
        val, U, steps = raw(E, Z, np.array(V), marked, len(V) - 5)
        for j, local in enumerate(slots):
            for k, p in local:
                assert not np.any((U[k] - p * Y[j]) % P)
        return val * jac % P, factor, steps

    before, _, cost1 = build(False)
    after, scalar, cost2 = build(True)
    for j, row in enumerate(readings):
        for a in row:
            scalar = scalar * int(Y[j, a]) % P
    assert before and scalar
    ratio = divide(after, before * scalar)
    assert ratio in (1, P - 1), (L, seed, ratio)
    return R, S, Y, frames, readings, before, after, ratio, cost1 + cost2


def rescale(L, R, S, Y, frames, readings, base, seed):
    B = incidence(5, EDGES)
    C = cycles(B)
    fixed = []
    for j, d in enumerate(L):
        fixed.extend([np.kron(f, C[:, j]) for f in frames[j][1:d]])
    fixed = np.asarray(fixed).T

    def evaluate(T, s):
        X = diag([divide(1, t) for t in T])
        A = X @ B @ inv(B.T @ X @ B) % P
        W = A @ s[:-1] % P
        F = np.concatenate((fixed, jacobian(W, C)[:, 1:]), axis=1)
        U = det(C @ diag(T) @ C.T)
        raw = divide(det(F) * prod(t ** (d - 1) for d, t in zip(L, T)), T[0] * U**H)
        mark = prod(int(W[j, a]) for j, AA in enumerate(readings) for a in AA)
        return raw, mark % P, W, A

    leading, w, y, A = evaluate(R, S)
    assert leading in (base, (-base) % P) and not np.any(y - Y)
    values = []
    for j, (i, k) in enumerate(EDGES):
        c = 3 + seed + j
        T = R.copy()
        T[j] = divide(T[j], c)
        s = S.copy()
        s[i] += (c - 1) * Y[j]
        s[k] -= (c - 1) * Y[j]
        val, z, y1, _ = evaluate(T, s)
        y2 = Y.copy()
        y2[j] = y2[j] * c % P
        assert not np.any(y2 - y1)
        M = np.eye(4, dtype=np.int64) + (c - 1) * np.outer(B[j], A[j])
        jac = pow(det(M), H, P)
        assert (
            divide(val * z * jac, c)
            == leading * w * pow(c, H - L[j] + 1 + len(readings[j]), P) % P
        )
        values.append([val, z, jac])
    return values


def main():
    info = json.loads(
        (Path(__file__).resolve().parent.parent / "rank.json").read_text()
    )
    samples = []
    rawcount = 0
    seen = set()
    for row in info["cases"]:
        i = row["index"]
        L = row["lengths"]
        assert det(row["coefficients_mod_p"]) == row["determinant"] != 0
        signs = set()
        for offset in (1, 2, 3):
            seed = 3 * i + offset
            R, S, Y, F, marks, b, a, sign, cost = chart(L, seed)
            output = rescale(L, R, S, Y, F, marks, b, seed)
            signs.add(sign)
            rawcount += cost
            samples.append([i, seed, b, a, sign, output])
        assert len(signs) == 1
        seen.add(tuple(L))
    assert len(seen) == 54
    print(
        json.dumps(
            dict(
                prime=P,
                parents=len(seen),
                child_loops=16,
                child_edges=49,
                chart_pairs=len(samples),
                full_volume_determinants=rawcount,
                scalings=10 * len(samples),
                positive_chart_pairs=sum(item[4] == 1 for item in samples),
                first_and_last=[samples[0], samples[-1]],
                hash=sha256(
                    json.dumps(samples, separators=(",", ":")).encode()
                ).hexdigest(),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
