"""The projected rectangular differential with the longer root strings."""

from collections import defaultdict
from itertools import combinations

import numpy as np
from flint import nmod_mat

import action as p
from band import R
from secondary_bounds import dim, get, mult

c = R


def nxt(x, N):
    a = x[6]
    selected_rows = x[7]
    for r, h in enumerate(selected_rows):
        if h >= 7 or h + 1 in selected_rows:
            continue
        d = 1 + a[h // 2] - a[(h + 1) // 2]
        yield (h, d, selected_rows[:r] + (h + 1,) + selected_rows[r + 1 :])


def short(X, N, tau):
    b = {}
    n = dim(X)
    offset = 0
    for x in X:
        for key, A in p.produce(x, N, tau, 2039, check=n <= 4).items():
            if key not in b:
                b[key] = np.zeros((n, 2039), np.int32)
            b[key][offset : offset + x[-1]] = A
        offset += x[-1]
        p.c.highest.cache_clear()
    return b


def stack(b, n):
    if not b:
        return nmod_mat(n, 0, R.P)
    return nmod_mat(np.concatenate([b[k] for k in sorted(b)], axis=1).tolist(), R.P)


def reduced_rank(X, N, tau, want=None):
    if not X:
        return 0
    n = dim(X)
    B = short(X, N, tau)
    A = stack(B, n)
    r = A.rank()
    if r == n or r == want:
        return r
    Q, nker = A.transpose().nullspace()
    assert nker == n - r
    # Keep only the d=2 part on the projected first-step kernel.
    C = defaultdict(lambda: np.zeros((nker, 2039), np.int32))
    offset = 0
    for x in X:
        ix = offset
        offset += x[-1]
        if not any(d == 2 for _, d, J in nxt(x, N)):
            continue
        if not any(Q[i, j] for i in range(ix, offset) for j in range(nker)):
            continue
        _, V, basis, out = p.reduced(x, N, tau)
        for j in range(nker):
            a = {}
            for i in range(ix, offset):
                if Q[i, j]:
                    R.axpy(a, out[i - ix], int(Q[i, j]))
            if not a:
                continue
            v = {}
            for i, c in a.items():
                i, y = basis[i]
                for f, z in V[i][1].items():
                    R.add(v, (f, y), z * c)
            for J, t in lifted(x, N, v, 2):
                for k, c in t.items():
                    C[J][j, R.code(*k)] = (int(C[J][j, R.code(*k)]) + c) % R.P
    D = {
        k: np.concatenate([B.get(k, np.zeros((n, 2039), np.int32)), C[k]], axis=0)
        for k in set(B) | set(C)
    }
    return stack(D, n + nker).rank()


def lifted(x, N, v, length=None):
    alpha, a, selected_rows = x[5:8]
    for r, h in enumerate(selected_rows):
        if h >= 7 or h + 1 in selected_rows:
            continue
        mu = tuple(N - 3 - z for z in reversed(alpha))
        d = 1 + a[h // 2] - a[(h + 1) // 2]
        if length is not None and d != length:
            continue
        row = h - r
        J = selected_rows[:r] + (h + 1,) + selected_rows[r + 1 :]
        sign = (-1) ** sum(j - i for i, j in enumerate(selected_rows[: r + 1]))
        u = v
        for s in range(d):
            t = {}
            for j, col in c.extend(u, 4 - r, mu).items():
                for (w, y), value in col.items():
                    for i in range(3):
                        D = c.Hmap(y, row, i)
                        if not D:
                            continue
                        for z1, cc in c.merge(w, j, i):
                            for y1, z in D.items():
                                c.add(t, (z1, y1), value * cc * z)
            u = t
            mu = c.inc(mu, 4 - r, 1)
        yield J, {k: sign * f % c.P for k, f in u.items()}


def long_rank(terms, N, tau):
    cols = []
    for x in terms:
        for _, v in c.invariants(x, N, tau):
            z = {}
            for J, t in lifted(x, N, v):
                for k, f in t.items():
                    c.add(z, (J, c.code(*k)), f)
            cols.append(z)
    return len(cols) - sum(1 for _ in c.nullspace(cols))


def tau_add(r):
    for ix in combinations(range(5), r):
        a = tuple(2 * (i == 0) + (i in ix) for i in range(5))
        if tuple(sorted(a, reverse=True)) == a:
            yield a


def create(A, r, h, t):
    for selected_rows in R.sh(h):
        alpha = tuple(A[i // 2] + k - i for k, i in enumerate(selected_rows))
        J = [j for j in range(8) if j not in selected_rows]
        g = tuple(A[i // 2] + k + 5 - i for k, i in enumerate(J))
        mu = tuple(8 - i for i in reversed(alpha))
        if min(mu) < 0:
            continue
        for x in range(3):
            w = ((0, 0, 1),) * x + ((1, 1, 1),) * (4 - x)
            if sum(mu) != sum(t) + 4 - x:
                continue
            V = mult(w, mu, t)
            L = R.spin(g)
            u = sum(L[i] * V[i] for i in V)
            if u:
                yield 17, 0, w, h, 0, alpha, A, selected_rows, g, V, L, u


def creation():
    for A in (9, 8, 7, 7), (8, 8, 8, 7):
        for r, h in (4, 6), (2, 5):
            for t in tau_add(r):
                T = list(create(A, r, h, t))
                n = dim(T)
                k = reduced_rank(T, 11, t)
                print("creation", A, r, h, t, n, k)
                assert n == k


def test(h, m, s):
    N = 11 + h
    T = get(h, m, s)
    L = get(h, m, s, 1)
    total = [0] * 4
    for g, X in sorted(T.items(), key=lambda x: (dim(x[1]), x[0])):
        tau = g[0]
        Y = L.get(g, [])
        d = dim(X)
        i = reduced_rank(Y, N, tau)
        o = reduced_rank(X, N, tau, d - i)
        if i + o < d:
            i = long_rank(Y, N, tau)
            o = long_rank(X, N, tau)
            print("strings", h, m, s, g, i, d, o)
        a = d - i - o
        assert a >= 0
        if a:
            assert (
                h == s == 0
                and m == 1
                and a == 1
                and g == ((2, 0, 0, 0, 0), 17, (9, 8, 8, 8), ((0, 1),) * 4)
            )
            assert len(X) == 1 and X[0][7] == (1, 2, 3, 4, 6)
        total = [v + y for v, y in zip(total, (i, d, o, a))]
        c.highest.cache_clear()
    print("ranks", h, m, s, *total, flush=True)
