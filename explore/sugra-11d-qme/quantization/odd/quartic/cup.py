"""Detect degree-five classes with one marked cubic."""

import json
from collections import Counter

from flint import nmod_mat

from active import K, active, bracket
from algebra import P, channels, qs, reduceq, three


def matrices(filename):
    return {
        (tuple(v), tuple(w), i): nmod_mat(a, P)
        for v, w, i, a in json.load(open(filename))
    }


def sizes(M):
    return {w: x.nrows() for (v, w, i), x in M.items()}


def offsets(B, w):
    z = {}
    n = 0
    for v, m in B.items():
        for b in range(len(active(v, w))):
            z[v, b] = n
            n += m
    return z, n


def columns(M, n=None):
    if n is not None:
        return [[int(M[i, j]) for j in range(n)] for i in range(M.nrows())]
    return [[int(x) for x in row] for row in M.tolist()]


def stack(Ms):
    return nmod_mat([row for m in Ms for row in columns(m)], P)


def join(Ms):
    return stack([m.transpose() for m in Ms]).transpose()


def descend(E, D, H):
    # quotient map on current exterior degree
    A = {}
    s = sizes(D)
    for w, d in s.items():
        top = []
        bot = []
        for (v, m, i), M in E.items():
            if m != w:
                continue
            top.append(M)
            if v not in H:
                bot.append(nmod_mat(d, M.ncols(), P))
            else:
                bot.append(D[v, w, i] * H[v])
        T = join(top)
        B = join(bot)
        R, n = T.rref()
        assert n == T.nrows()
        ix = [next(j for j in range(T.ncols()) if R[i, j]) for i in range(n)]
        X = nmod_mat([[int(M[i, j]) for j in ix] for M in [T] for i in range(n)], P)
        Y = nmod_mat([[int(B[i, j]) for j in ix] for i in range(d)], P)
        A[w] = Y * X.inv()
        assert A[w] * T == B and A[w].rank() == d
    return A


def qr(V, w, aa):
    basis = {}
    for u, zz in channels(V).items():
        for b, (j, _) in enumerate(channels(u).get(w, [])):
            for a, (_, q) in enumerate(zz):
                f = three(u, j, {qs[i]: t for i, t in q.items()})
                z = Counter()
                for x, t in f.items():
                    for k, l in reduceq(*x[:3]):
                        for y, h in reduceq(*x[3:]):
                            z[k, qs[y]] += t * l * h
                z = {k: t % P for k, t in z.items() if t % P}
                x = {(u, a, b): 1}
                while z:
                    k = min(z)
                    if k in basis:
                        t = z[k]
                        for h, y in zip((z, x), basis[k]):
                            for i, val in y.items():
                                v = (h.get(i, 0) - val * t) % P
                                if v:
                                    h[i] = v
                                else:
                                    h.pop(i, None)
                    else:
                        t = pow(z[k], -1, P)
                        basis[k] = tuple(
                            {s: c * t % P for s, c in h.items()} for h in (z, x)
                        )
                        break
                assert z, (V, u, w, a, b)
    for c, (_, zz) in enumerate(aa):
        z = bracket(zz)
        x = {}
        while z:
            k = min(z)
            assert k in basis, (V, w, c, k)
            t = z[k]
            for i, val in basis[k][0].items():
                v = (z.get(i, 0) - val * t) % P
                if v:
                    z[i] = v
                else:
                    z.pop(i, None)
            for i, val in basis[k][1].items():
                x[i] = (x.get(i, 0) + val * t) % P
        for (u, a, b), val in x.items():
            if val:
                yield c, u, a, b, val


def lift(w, E4, E5, E6, M4):
    X, h = offsets(sizes(E4), w)
    T, r = offsets(K(4), w)
    d = sizes(E6).get(w, 0)
    A = nmod_mat(d, h, P)
    B = nmod_mat(r, h, P)
    for v in sizes(E4):
        if (v, 0) not in X:
            continue
        for c, u, i, j, val in qr(v, w, active(v, w)):
            if (v, u, i) not in E5 or (u, w, j) not in E6:
                continue
            mat = (E6[u, w, j] * E5[v, u, i]) * val
            k = X[v, c]
            for a, row in enumerate(columns(mat)):
                for b, t in enumerate(row):
                    if t:
                        A[a, k + b] += t
        if v in M4:
            for c in range(len(active(v, w))):
                k = X[v, c]
                l = T[v, c]
                for a, row in enumerate(columns(M4[v])):
                    for b, t in enumerate(row):
                        if t:
                            B[l + a, k + b] += t
    N, s = A.nullspace()
    C = B * nmod_mat(columns(N, s), P)
    return C, (A.nrows(), A.ncols(), A.rank())
