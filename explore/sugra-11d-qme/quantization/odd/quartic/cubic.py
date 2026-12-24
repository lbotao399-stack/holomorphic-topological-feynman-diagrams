"""One-cubic cycles and their restrictions on the five remaining quadratics."""

import json
import pickle
from pathlib import Path

import numpy as np

from active import K, active, load_maps, make
from algebra import P, passive
from coproduct import block, decomp, fl, np1, piv, targets7
from cup import offsets, qr
from secondary import inds


def character7():
    d = {}
    high = passive("fifth.log")
    for line in Path("full.log").read_text().splitlines():
        t = list(map(int, line.split()))
        w = tuple(t[1:6])
        if sum(w) != 7:
            continue
        d[w] = (
            t[12],
            t[13],
            K(7).get(w, 0)
            - sum((-1) ** (7 - i) * c for i, c in enumerate(t[7:], 1))
            + high[w],
        )
    return d


def project7(w, prev, old, M, C, pi, z):
    c6, c7, coho = z
    rank = c7 - K(7).get(w, 0)
    T, m = decomp(old, w)
    S, n = offsets(prev, w)
    assert n == c6
    Q, d = offsets(K(5), w)
    P0 = np.zeros((d, n), np.int64)
    R = np.zeros((m, n), np.int64)
    for v, r in prev.items():
        if (v, 0) not in S:
            continue
        for i, (g, t) in enumerate(active(v, w)):
            if v not in pi:
                continue
            x = pi[v]
            j = Q[v, i]
            l = S[v, i]
            P0[j : j + x.shape[0], l : l + r] = x
        for c, u, i, j, t in qr(v, w, active(v, w)):
            if (v, u, i) not in M:
                continue
            r0 = S[v, c]
            R[T[u, j], r0 : r0 + r] += t * M[v, u, i]
    R %= P

    B = block(prev, old, M, C, w, rank + 64)
    Y = B.astype(np.float64) @ R.astype(np.float64)
    del B, R
    A = fl(Y.astype(np.int64) % P)
    del Y
    H, a = A.rref(inplace=True)
    assert a == rank, (w, a, rank)
    V = np1(H)[:a]
    p = piv(V)
    G = (P0 - P0[:, p] @ V) % P
    A = make(w, 5, K(4), K(5), load_maps(5))
    D = make(w, 4, K(3), K(4), load_maps(4))
    assert A.rank() + D.rank() + 3 * (w == (2, 2, 1, 1, 1)) == A.ncols()
    Z = np1(A)
    U = np.concatenate([Z, G], axis=1)
    W = fl(U)
    ids = [j - A.ncols() for j in inds(W) if j >= A.ncols()]
    assert len(ids) == coho - int(w == (5, 1, 1, 1, -1))
    out = G[:, ids]
    F = fl(out)
    M1 = make(w, 6, K(5), K(6), load_maps(6))
    assert not (M1 * F).rank()
    print(*w, n, c7, rank, d, A.rank(), coho, len(ids), flush=True)
    return out.tolist()


def run():
    targets = targets7()
    with open("exterior.pkl", "rb") as f:
        A = pickle.load(f)
    prev, pi = A[5][0], A[5][3]
    old, M, C = A[6][:3]
    char = character7()
    result = []
    for w in sorted(targets):
        rows = project7(w, prev, old, M, C, pi, char[w])
        result.append([w, rows])
        with open("cubic.json", "w") as f:
            json.dump(result, f)


if __name__ == "__main__":
    run()
