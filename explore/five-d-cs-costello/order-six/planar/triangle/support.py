"""Pointwise support by restricting the metric two-form at one positive point."""

from tri import diags, tri
from itertools import combinations
from hashlib import sha256
from collections import Counter
import json
from itertools import permutations
from functools import cache
import numpy as np
from flint import nmod_mat

P = 1000003
assert all(P % i for i in range(2, 1001))


@cache
def pairs(n):
    columns = list(combinations(range(n), 2))

    def routes(v):
        if not v:
            yield (), 1
            return
        for j in range(1, len(v)):
            e = columns.index((v[0], v[j]))
            for a, c in routes(v[1:j] + v[j + 1 :]):
                yield (e,) + a, (-1) ** (j + 1) * c

    A = []
    B = []
    for a, c in routes(tuple(range(n))):
        A.append((*a, c))
        for p in permutations(a):
            B.append((*p, c))
    return (np.asarray(columns).T, np.array(A).T, np.array(B).T)


def mat(a, p):
    return nmod_mat(a.tolist(), p)


def check(T, t, p):
    E = diags(T)
    n = len(E) // 3
    row = np.vstack((np.zeros((3, n), dtype=int), np.eye(n, dtype=int)))
    off = np.zeros((3 + n, 2), dtype=int)
    off[:3] = [(0, 0), (1, 0), (0, 1)]
    i, j = np.array(E).T
    C = row[i] - row[j]
    M = C.T @ (t[:, None] * C) % p
    mat0 = mat(M, p)
    assert mat0.det()
    J = np.array(mat0.inv().tolist(), dtype=int)
    X = off[i] - off[j]
    R = -(C.T @ (t[:, None] * X)) % p
    Y = J @ R % p
    W = (C @ Y + X) % p
    H = -np.vstack([C.T * W[:, a] for a in range(2)]) % p
    H[:, -1] = np.array([*R[:, 0], *([0] * n)]) % p
    ker, q = mat(H, p).nullspace()
    assert q == n
    L = np.asarray(ker.tolist(), dtype=int)[:, :n].T
    L[:, -1] = 0
    Z = np.array([C.T @ (l[:, None] * C) for l in L]) % p
    (a, b), A, B = pairs(n)
    TMP = (Z[a] @ J % p) @ Z[b] % p
    R = ((TMP[:, a, b] - TMP[:, b, a]) % p).T
    M = A[-1][:, None] * B[-1][None, :]
    for i, j in zip(A[:-1], B[:-1]):
        M = M * R[i[:, None], j[None, :]] % p
    return int(M.sum()) % p


def separator_sets(T):
    graph = set(diags(T)) | {(0, 1), (1, 2), (0, 2)}
    outer = (0, 1, 2)
    n = (len(T) - 1) // 2
    faces = {tuple(sorted(t)) for t in T} | {outer}
    inside = []
    for s in combinations(range(n + 3), 3):
        if s in faces or not set(combinations(s, 2)) <= graph:
            continue
        remain = set(range(n + 3)) - set(s)
        ext = {i for i in remain if i < 3}
        while True:
            adjacent = {i for e in graph if set(e) & ext for i in e if i in remain}
            if adjacent <= ext:
                break
            ext |= adjacent
        inner = remain - ext
        assert inner
        inside.append((s, inner))
    return inside


def separators(T):
    return [(s, len(inner)) for s, inner in separator_sets(T)]


def classification(T):
    sep = separators(T)
    if not sep:
        return "irreducible"
    if len(sep) > 1:
        return "multiple"
    ((a, n),) = sep
    if 1 not in a or 0 in a:
        return "fixed"
    if n % 2 == 0:
        return "even"
    return "one-" + str(n)


def sample(h, i, r):
    return np.array(
        [
            1 + int.from_bytes(sha256(f"{h},{i},{r},{j}".encode()).digest()[:4], "big") % 99999
            for j in range(3 * h)
        ]
    )


def verify(h):
    d = Counter()
    rows = []
    for i, T in enumerate(tri(h)):
        cls = classification(T)
        d[cls] += 1
        predicted = cls not in ("multiple", "fixed", "even")
        value = check(T, sample(h, i, 0), P)
        assert bool(value) == predicted, (h, i, cls, value)
        if predicted:
            rows.append([i, value])
    return dict(
        interior=h,
        total=sum(d.values()),
        classes=dict(sorted(d.items())),
        nonzero=len(rows),
        witnesses=rows,
    )


if __name__ == "__main__":
    print(json.dumps([verify(h) for h in (2, 4, 6)], indent=2))
