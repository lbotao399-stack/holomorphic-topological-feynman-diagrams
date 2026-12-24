"""The positive Witt equations for the ordinary and marked collision through order three."""

from collections import Counter
from functools import cache
from itertools import combinations

import numpy as np
from flint import nmod_mat

p = 251


@cache
def exps(k, D, lo=0):
    if k < 0 or D < k * lo + k * (k - 1) // 2:
        return ()
    if k == 0:
        return ((),) if D == 0 else ()
    return tuple((i, *v) for i in range(lo, D + 1) for v in exps(k - 1, D - i, i + 1))


@cache
def cells(d, offset):
    out = []
    for mark in (0, 1):
        D = 16 + d - 5 * mark
        q = offset + 2 * (1 - mark)
        if q < 0:
            continue
        for j in range(D + 1):
            for w in exps(q, j, 1):
                for a in range(D - j + 1 if mark else 1):
                    for T in exps(3 + mark, D - j - a):
                        out.append((mark, w, a, T))
    return out


@cache
def C(h):
    if not h:
        return {(): 1}
    v = Counter()
    for j in range(1, h + 1):
        for w, x in C(h - j).items():
            v[tuple(sorted((-j, *w)))] += (-pow(h, -1, p) * x) % p
    return v


@cache
def PBW(w):
    for i, (a, b) in enumerate(zip(w, w[1:], strict=False)):
        if a > b:
            out = Counter(PBW((*w[:i], b, a, *w[i + 2 :])))
            if a > 0:
                c, j = (b - a, a + b) if b > 0 else (-b, b - a)
                for z, u in PBW((*w[:i], j, *w[i + 2 :])).items():
                    out[z] += c * u
            return out
    return {w: 1}


def inserted(a, w):
    if a in w:
        return (), 0
    return tuple(sorted((a, *w))), (-1) ** sum(b < a for b in w)


def matrix(d, h, offset=0):
    """Operator-valued rows of the cochain differential raising internal degree by h."""
    assert 0 <= h <= d <= 3
    columns = cells(d - h, offset)
    rows = cells(d, offset + 1)
    ids = {w: i for i, w in enumerate(columns)}
    mats = {}
    for i, (m, w, a, T) in enumerate(rows):

        def put(z, b, c=(), i=i):
            if not b:
                return
            if c not in mats:
                mats[c] = np.zeros((len(rows), len(columns)), dtype=np.int64)
            mats[c][i, ids[z]] += b

        if h == 0:
            for j, k in combinations(range(len(w)), 2):
                y, g = inserted(w[j] + w[k], w[:j] + w[j + 1 : k] + w[k + 1 :])
                put((m, y, a, T), g * (w[k] - w[j]) * (-1) ** (j + k + 1))
        for idx, j0 in enumerate(w):
            f = (-1) ** idx
            y = w[:idx] + w[idx + 1 :]
            if h == j0:
                r = (m, y, a, T)
                put(r, -f, (h,))
                put(r, f * ((9 + m) * 2 - 5 * (j0 + 1)) * pow(2, -1, p), (-j0,))
                for k in range(1, j0):
                    put(r, f * pow(2, -1, p), tuple(sorted((-k, k - j0))))
            if not h and m:
                put((m, y, a + j0, T), f * (a - 2 * (j0 + 1)))
            if h < j0:
                for k, t in enumerate(T):
                    v, g = inserted(t + j0 - h, T[:k] + T[k + 1 :])
                    put(
                        (m, y, a, v),
                        g * f * (-1) ** k * ((t + j0 + 7) if h == 0 else 1),
                        () if not h else (-h,),
                    )
        if m:
            for k, t in enumerate(T):
                y, g = inserted(a + t + 5 - h, w)
                assert a + t + 5 - h >= 2
                for J, r in C(h).items():
                    put((0, y, 0, T[:k] + T[k + 1 :]), (-1) ** k * g * r, J)
    return {w: v % p for w, v in mats.items()}


def piv(A):
    A = nmod_mat(A.tolist(), p)
    R, n = A.rref()
    return np.argmax(np.array(R.tolist(), dtype=np.int64)[:n] != 0, axis=1)


def inverse(A):
    return np.array(nmod_mat(A.tolist(), p).inv().tolist(), dtype=np.int64)


def split(d):
    """Kill boundary coordinates, then retain a square invertible pivot block."""
    B = matrix(d, 0, -1)[()]
    A = matrix(d, 0)[()]
    assert not np.any(A @ B % p)
    g = piv(B.T)
    k = np.setdiff1d(np.arange(A.shape[1]), g)
    c = k[piv(A[:, k])]
    u = np.setdiff1d(k, c)
    r = piv(A[:, c].T)
    assert len(c) == len(r)
    inv = inverse(A[r, :][:, c])
    print("jet", d, A.shape, len(g), len(c), len(u), flush=True)
    return A, r, c, u, inv


def compositions():
    for d in range(4):
        for h in range(d + 1):
            terms = {}
            for r in range(h + 1):
                X = matrix(d, r)
                Y = matrix(d - r, h - r, -1)
                for a, A in X.items():
                    for b, B in Y.items():
                        prod = A @ B
                        for i, v in PBW(a + b).items():
                            terms[i] = terms.get(i, 0) + v * prod
            assert not any(np.any(z % p) for z in terms.values())
    print("All two-step compositions from degree twelve vanish through order three")


def all_ops():
    """Solve pivot rows in order, retaining unforced coordinates in orders zero and one."""
    sol = []
    for d in range(4):
        A, r, c, u, inv = split(d)
        assert len(u) == (2 if d == 0 else 1 if d == 1 else 0)
        b = {}
        for h in range(1, d + 1):
            for v, E in matrix(d, h).items():
                for w, F in sol[d - h].items():
                    R = E @ F
                    for z, a in PBW(v + w).items():
                        if z not in b:
                            b[z] = np.zeros((A.shape[0], 3), dtype=np.int64)
                        b[z] += a * R
        x = {}
        if len(u):
            X = np.zeros((A.shape[1], 3), dtype=np.int64)
            X[u, :] = (
                np.eye(3, dtype=np.int64)[: len(u)]
                if d == 0
                else np.eye(3, dtype=np.int64)[2:]
            )
            b[()] = A @ X
            x[()] = X
        R = []
        for w, F in b.items():
            if w not in x:
                x[w] = np.zeros((A.shape[1], 3), dtype=np.int64)
            x[w][c, :] = -inv @ (F[r, :] % p) % p
            R.append((A[:, c] @ x[w][c, :] + F) % p)
        R = np.concatenate(R, axis=1)
        pivots = piv(R.T)
        print("compatibility rank", d, len(pivots), flush=True)
        assert len(pivots) == int(d == 3)
        for i in pivots:
            coeff = {
                v: z for v, z in zip(b, R[i].reshape((-1, 3)), strict=True) if np.any(z)
            }
            print("row", i, "word and coefficients")
            for v in sorted(coeff):
                print(v, *map(int, coeff[v]))
            yield d, coeff
        sol.append(x)
