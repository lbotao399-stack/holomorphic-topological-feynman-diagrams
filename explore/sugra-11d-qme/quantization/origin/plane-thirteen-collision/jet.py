"""Positive Witt and marked compatibility on the six-label collision."""

from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np

src = Path(__file__).resolve().parents[1]
tt = run_path(str(src / "plane-thirteen-jet" / "jet.py"))
exps = tt["exps"]
piv = tt["piv"]
inverse = tt["inverse"]
inserted = tt["inserted"]
C = tt["C"]
p = 251


def inv(a):
    return pow(a, -1, p)


@cache
def pbw(w, d):
    """Normal order products acting on internal degree d. A negative letter -i denotes P_i."""
    if -1 in w:
        return {}
    if 0 in w:
        i = w.index(0)
        n = 41 + d + sum(abs(x) for x in w[i + 1 :])
        return {v: n * b % p for v, b in pbw(w[:i] + w[i + 1 :], d).items()}
    for i, (a, b) in enumerate(zip(w, w[1:])):
        if a > b:
            out = Counter(pbw((*w[:i], b, a, *w[i + 2 :]), d))

            def add(slots, coef, i=i, out=out):
                for v, k in pbw(w[:i] + slots + w[i + 2 :], d).items():
                    out[v] += k * coef

            if a > 0:
                if b < 0:
                    add((b - a,), -b)
                    add((-a - 1, b + 1), b * inv(6))
                else:
                    add((a + b,), b - a)
                    add((-a - 1, b - 1), -(b + 1) * inv(6))
                    add((-b - 1, a - 1), (a + 1) * inv(6))
            return {k: x % p for k, x in out.items() if x % p}
    return {w: 1}


@cache
def cells(d, offset=0):
    out = []
    for mark in (0, 1):
        D = 10 + d - 5 * mark
        q = 1 + offset - 2 * mark
        if q < 0:
            continue
        for j in range(D + 1):
            for w in exps(q, j, 1):
                for a in range(D - j + 1 if mark else 1):
                    for T in exps(4 + mark, D - j - a):
                        out.append((mark, w, a, T))
    return out


def matrix(d, h, offset=0):
    """Internal-degree increment h from total degree 13 + offset."""
    columns = cells(d - h, offset)
    rows = cells(d, offset + 1)
    ids = {w: i for i, w in enumerate(columns)}
    mats = {(): np.zeros((len(rows), len(columns)), dtype=np.int64)} if not h else {}
    for i, (m, w, a, T) in enumerate(rows):

        def put(z, b, c=(), i=i):
            if not b or -1 in c:
                return
            if c not in mats:
                mats[c] = np.zeros((len(rows), len(columns)), dtype=np.int64)
            mats[c][i, ids[z]] += b

        if h == 0:
            for j, k in combinations(range(len(w)), 2):
                y, g = inserted(w[j] + w[k], w[:j] + w[j + 1 : k] + w[k + 1 :])
                put((m, y, a, T), g * (w[k] - w[j]) * (-1) ** (j + k + 1))
        for idx, j in enumerate(w):
            f = (-1) ** idx
            y = w[:idx] + w[idx + 1 :]
            if h == j:
                r = (m, y, a, T)
                put(r, -f, (h,))
                put(r, f * (10 + m - 5 * (j + 1) * inv(2)), (-j,))
                for k in range(1, j):
                    put(r, f * inv(2), tuple(sorted((-k, k - j))))
            if h == j + 1:
                for k, t in enumerate(y):
                    if t <= 1:
                        continue
                    u, g = inserted(t - 1, y[:k] + y[k + 1 :])
                    put((m, u, a, T), -f * g * (-1) ** k * (t + 1) * inv(6), (-h,))
                for k, t in enumerate(T):
                    if t == 0:
                        continue
                    v, g = inserted(t - 1, T[:k] + T[k + 1 :])
                    put((m, y, a, v), -f * g * (-1) ** k * t * inv(6), (-h,))
            if h < j:
                for k, t in enumerate(T):
                    v, g = inserted(t + j - h, T[:k] + T[k + 1 :])
                    put(
                        (m, y, a, v),
                        g * f * (-1) ** k * ((t + j + 7) if h == 0 else 1),
                        () if not h else (-h,),
                    )
        if m and h <= 6:
            for k, t in enumerate(T):
                j = a + t + 5 - h
                if j <= 0:
                    continue
                y, g = inserted(j, w)
                for u, r in C(h).items():
                    put((0, y, 0, T[:k] + T[k + 1 :]), (-1) ** k * g * r, u)
    return {w: v % p for w, v in mats.items()}


def comp():
    """Check the ordinary compositions in all orders, and marked ones before moment relations."""
    for d in range(1, 11):
        for h in range(1, d + 1):
            Z = {}
            for r in range(h + 1):
                X = matrix(d, r)
                Y = matrix(d - r, h - r, -1)
                for a, A in X.items():
                    for b, B in Y.items():
                        E = A @ B % p
                        if not np.any(E):
                            continue
                        for key, v in pbw(a + b, d - h).items():
                            Z[key] = Z.get(key, 0) + E * v
            n = sum(1 for x in cells(d, 1) if not x[0])
            assert all(not np.any((A if h < 5 else A[:n]) % p) for A in Z.values())
    print("ordinary d squared through 10, marked composition through 4", flush=True)


def solve(selected=None):
    """Remove boundary coordinates, solve pivot rows and retain selected compatibility equations."""
    sols = []
    if selected is None:
        selected = {7: [97], 8: [136], 9: [109, 191]}
    out = {}
    for d in range(11):
        B = matrix(d, 0, -1)[()]
        A = matrix(d, 0)[()]
        assert not np.any(A @ B % p)
        rm = piv(B.T)
        ids = np.setdiff1d(np.arange(A.shape[1]), rm)
        matched = ids[piv(A[:, ids])]
        J = piv(A[:, matched].T)
        V = np.setdiff1d(ids, matched)
        T = inverse(A[J, :][:, matched])
        assert len(V) == int(1 <= d <= 4)
        G = {}
        for h in range(1, d):
            for v, E in matrix(d, h).items():
                for w, F in sols[d - h].items():
                    Y = E @ F % p
                    if not np.any(Y):
                        continue
                    for z, k in pbw(v + w, d - h - sum(map(abs, w))).items():
                        G[z] = G.get(z, 0) + Y * k
        X = {}
        if len(V):
            F = np.zeros((A.shape[1], 4), dtype=np.int64)
            F[V, d - 1] = 1
            G[()] = A @ F
            X[()] = F
        R = []
        for w, Q in G.items():
            if w not in X:
                X[w] = np.zeros((A.shape[1], 4), dtype=np.int64)
            X[w][matched] = -T @ (Q[J] % p) % p
            R.append((A[:, matched] @ X[w][matched] + Q) % p)
        H = np.column_stack(R) if R else np.zeros((len(A), 0), dtype=np.int64)
        print(
            "degree",
            d,
            "matrix",
            *A.shape,
            "boundaries solved free",
            len(rm),
            len(matched),
            len(V),
            flush=True,
        )
        if d in selected:
            out[d] = []
            for i in selected[d]:
                row = {
                    v: y
                    for v, y in zip(G, H[i].reshape((-1, 4)), strict=True)
                    if np.any(y)
                }
                print("equation", i, cells(d, 1)[i], "words", len(row), flush=True)
                assert all(
                    all(not y[k] or sum(map(abs, w)) == d - k - 1 for k in range(4))
                    for w, y in row.items()
                )
                out[d].append(row)
        elif d < 10:
            assert not np.any(H)
        sols.append(X)
    return out
