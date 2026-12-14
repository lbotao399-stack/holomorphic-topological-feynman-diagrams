"""Height rank and exact rational changes of variables on rooted triangulations."""

from collections import Counter
from hashlib import sha256
from math import comb
import json
import numpy as np
from rooted_support import pieces, separators, P, mat
import tri


def columns(T, b, trial):
    E = tri.diags(T)
    a, d = np.asarray(E).T
    w = np.asarray(
        [
            1
            + int.from_bytes(sha256(f"{b},{trial},{k}".encode()).digest()[:4], "big")
            % 99999
            for k in range(3 * b)
        ],
        dtype=np.int64,
    )
    C = np.vstack([np.zeros((3, b), np.int64), np.eye(b, dtype=np.int64)])
    D = (C[a] - C[d]).T
    F = D @ (w[:, None] * D.T) % P
    L = mat(F)
    if not L.det():
        return None
    G = np.asarray(L.inv().tolist(), dtype=np.int64)
    if not G.diagonal().all():
        return None
    X = np.zeros((b + 3, 2), np.int64)
    X[1:3] = np.eye(2, dtype=np.int64)
    X[3:] = G @ (-D @ (w[:, None] * (X[a] - X[d])) % P) % P
    planar = np.vstack([D * (X[a, k] - X[d, k]) for k in (0, 1)]) % P
    assert not (planar @ w % P).any()
    assert mat(planar).rank() == 2 * b
    return w, D, G, X, planar, int(L.det())


def evaluate(data, r, expected, check=False):
    w, D, G, X, planar, U = data
    b = len(G)
    force = pow(int(G[r, r]), -1, P)
    height = G[:, r] * force % P
    spatial = D * (D.T @ height % P) % P
    order = [i for i in range(b) if i != r]
    R = np.vstack([planar, spatial[order], spatial[r]])
    J = mat(R)
    assert not ((R[:-1] @ w) % P).any() and int(R[-1] @ w) % P == force
    rank = J.rank()
    assert rank <= expected
    if rank != expected:
        return None
    if not check:
        return rank
    assert expected == 3 * b
    h = int(J.det())
    assert h
    # Direct inverse and direct derivative via the two grounded solvers.
    last = np.zeros((3 * b, 1), dtype=np.int64)
    last[-1, 0] = 1
    recovered = np.array(mat(R).solve(mat(last)).tolist(), dtype=np.int64).ravel()
    assert np.array_equal(recovered * force % P, w)
    B = G - np.outer(height, G[r, :])
    M = B[np.ix_(order, order)] % P
    d = mat(
        np.vstack(
            [-G @ planar[:b, :-1], -G @ planar[b:, :-1], -M @ spatial[order, :-1]]
        )
        % P
    )
    jac = int(d.det())
    assert jac * U**3 % P == (-1) ** (3 * b - 1) * int(w[-1]) * h % P
    return h, jac, U, force


def rank_counts(b):
    # Lagrange coefficient of (1-z)^h (1+z)^(2h) for z=y(1+z)^4
    def width(h, d):
        if d == 0:
            return 1
        c = sum(
            (-1) ** j
            * comb(h - 1, j)
            * (
                comb(2 * h + 4 * d - 1, d - 1 - j)
                - (3 * comb(2 * h + 4 * d - 1, d - 2 - j) if j < d - 1 else 0)
            )
            for j in range(min(d, h))
        )
        assert (h * c) % d == 0
        return h * c // d

    return [
        [a - 1, comb(3 * a, a) // (2 * a + 1) * width(2 * a + 1, b - a)]
        for a in range(1, b + 1)
    ]


def census(b):
    count = Counter()
    out = sha256()
    trials = Counter()
    for i, raw in enumerate(pieces(3, b)):
        T = [tuple(raw[k : k + 3]) for k in range(0, len(raw), 3)]
        cuts = separators(T)
        for j in range(10):
            data = columns(T, b, (i, j))
            if data is None:
                continue
            rows = []
            for r in range(b):
                lost = set().union(*(I for S, I in cuts if r + 3 not in I))
                rank = evaluate(data, r, 3 * b - len(lost))
                if rank is None:
                    break
                rows.append(rank - 2 * b - 1)
            else:
                assert j == 0 or all(v >= 0 for v in rows)
                count.update(rows)
                trials[j] += 1
                out.update(bytes([j, *rows]))
                break
        else:
            raise ValueError(i)
    assert [list(q) for q in sorted(count.items())] == rank_counts(b)
    return dict(
        interior=b,
        disks=len(pieces(3, b)),
        ranks=sorted(count.items()),
        trial_counts=sorted(trials.items()),
        digest=out.hexdigest(),
    )


def tower(b):
    # Repeated subdivision of the newest triangular face.
    T = ((0, 1, 2),)
    for k in range(b):
        t = max(T, key=lambda t: (max(t), t))
        T = tri.star(T, t, k + 3)
    return T


def run():
    tests = []
    for b in [1, 2, 3, 4, 5, 6, 7, 9, 12, 21, 31, 47]:
        T = tower(b)
        assert all(b + 2 in I for S, I in separators(T))
        data = columns(T, b, "tower")
        tests.append([b, *evaluate(data, b - 1, 3 * b, True)])
    return dict(
        rank47=rank_counts(47), tower=tests, census=[census(b) for b in range(1, 8)]
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
