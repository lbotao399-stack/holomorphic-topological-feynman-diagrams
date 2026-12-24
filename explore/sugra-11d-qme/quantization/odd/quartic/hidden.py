"""Test the remaining one-cubic coefficient before restricting the quadratics."""

import pickle
from collections import Counter

import numpy as np

from active import K, active, add, extend1, load_maps, make, productL, project, rc
from algebra import indices
from coproduct import P, block, channels, coordinated, coordinates, decomp, fl, np1, piv
from cup import offsets, qr
from secondary import convert, inds, liftquad, prec

h = (5, 1, 1, 1, -1)
last = (4, 2, 1, 1, 0)


def pairord(v, w, i, raw):
    t = add(w, i)
    m = tuple(x - y for x, y in zip(t, v))
    a = v
    g = raw
    for k in reversed(indices):
        for _ in range(m[k]):
            g = extend1(a, k, 1, g, 4)
            a = add(a, k)
    z = extend1(t, i, -1, g, 4)
    return {(x[:4], x[4:]): b for x, b in z.items()}


def pairbasis(v, w):
    raw = {}
    for u in productL(v, 3):
        for j, (p, _) in enumerate(active(u, w)):
            for i, (_, q) in enumerate(active(v, u)):
                f = pairord(u, w, p, q)
                g = Counter()
                for (x, y), c in f.items():
                    for a, t in rc((x[0], *sorted(x[1:]))):
                        g[a, y] += c * t
                raw[u, i, j] = {z: t % P for z, t in g.items() if t % P}
    return raw


def Ydelta(v, u, old, X, Y):
    old[v]
    mats = [None] * len(active(v, u))
    for c, t, i, j, a in qr(v, u, active(v, u)):
        if (v, t, i) not in X or (t, u, j) not in Y:
            continue
        A = Y[t, u, j] @ X[v, t, i]
        if mats[c] is None:
            mats[c] = np.zeros_like(A)
        mats[c] += a * A
    return [M % P if M is not None else None for M in mats]


def boundaries(A, h, w):
    old, X = A[h - 2][0], A[h - 1][1]
    mid, Y = A[h - 1][0], A[h][1]
    now = A[h][0]
    T, m = offsets(now, w)
    S, n = offsets(mid, w)
    U = np.zeros((m, n), np.int64)
    for v, k in mid.items():
        if (v, 0) not in S:
            continue
        for c, u, i, b, t in project(v, w):
            if (v, u, i) not in Y:
                continue
            off = T[u, b]
            f = S[v, c]
            U[off : off + now[u], f : f + k] += t * Y[v, u, i]
    U %= P
    blocks = [U]
    for v, k in old.items():
        values = pairbasis(v, w)
        if not values:
            continue
        basis = coordinated(values)
        items = list(values)
        M = np.zeros((len(items), len(items)), np.int64)
        for j, key in enumerate(items):
            z = coordinates(basis, {(y, x): c for (x, y), c in values[key].items()})
            M[j, j] = 1
            for i, a1 in z.items():
                M[items.index(i), j] -= a1
        R, s = fl(M % P).rref()
        cols = piv(np1(R)[:s])
        J = M[:, cols]
        if s == 0:
            continue
        delta = {
            u: Ydelta(v, u, old, X, Y) for u in {v1 for v1, i, j in items if v1 in now}
        }
        W = np.zeros((m, s * k), np.int64)
        for l, (u, i, j) in enumerate(items):
            if u not in now:
                continue
            mat = delta[u][i]
            if mat is None:
                continue
            t = T[u, j]
            for b in range(s):
                c = J[l, b]
                if c:
                    W[t : t + now[u], b * k : (b + 1) * k] += c * mat
        blocks.append(W % P)
    return np.concatenate(blocks, axis=1)


def hidden(A):
    w = h
    prev, _, _, pi = A[5]
    old, M, C, _ = A[6]
    T, m = decomp(old, w)
    S, n = offsets(prev, w)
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
    B = block(prev, old, M, C, w, 320)
    D = (B @ R) % P
    assert fl(D).rank() == 198
    b = np1(make(w, 5, K(4), K(5), load_maps(5)))
    A0 = boundaries(A, 5, w)
    print("source", A0.shape, fl(A0).rank(), flush=True)
    assert A0.shape == (451, 318)
    assert fl(A0).rank() == 248
    assert not np.any(D @ A0 % P)
    mat = fl(np.block([[D, np.zeros((len(D), b.shape[1]), np.int64)], [P0, b]]))
    Nc, k = mat.nullspace()
    N = np1(Nc)[:n, :k]
    s = fl(np.concatenate([A0, N], axis=1))
    pos = [j - A0.shape[1] for j in inds(s) if j >= A0.shape[1]]
    assert len(pos) == 1, pos
    return N[:, pos[0]]


def test(A, x, w):
    v = h
    B, U = A[5][0], A[6][0]
    Y = A[6][1]
    S, _ = offsets(B, v)
    T, m = offsets(U, w)
    col = np.zeros(m, np.int64)
    path = channels(v)[w][0][0]
    assert len(channels(v)[w]) == 1
    for (c, j), r in S.items():
        g = active(c, v)[j][1]
        z = liftquad(g, v, path)
        e = convert(z, prec(c, w))
        for (u, a, b), coef in e.items():
            if (c, u, a) not in Y:
                continue
            M = Y[c, u, a]
            t = T[u, b]
            col[t : t + U[u]] += coef * (M @ x[r : r + B[c]])
    col %= P
    W = boundaries(A, 6, w)
    print("target", w, W.shape, flush=True)
    AA = fl(np.concatenate([W, col[:, None]], axis=1))
    p = inds(AA)
    assert W.shape == (2450, 2356) and len(p) == 1584 and max(p) == W.shape[1]
    print("pair rank", len(p), max(p) == W.shape[1], flush=True)


def main():

    with open("exterior.pkl", "rb") as f:
        A = pickle.load(f)
    x = hidden(A)
    print("hidden", len(x), flush=True)
    test(A, x, last)


if __name__ == "__main__":
    main()
