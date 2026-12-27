"""Strict degree three, three free labelled slots, two frozen waves."""

from pathlib import Path
import sys, subprocess, os
from functools import cache

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from frame9 import *


@cache
def labels(h, w, r):
    if r == 0:
        return plain(h, w)
    s = sum(w)
    if h < 0 or s < h - r or w[0] > s + h + r:
        return []
    out = []
    for j in range(-1, s - h + r):
        for t in fields(j):
            if j + 1 - t[0][0] > s + h + r - w[0]:
                continue
            z = minus(w, t[0])
            out.extend(x + (t,) for x in labels(h, z, r - 1))
    return out


def two(h, w):
    return labels(h, w, 3)


def bd(t, ordinary=False):
    out = Counter()
    h = len(t) - 3
    for i, j in combinations(range(len(t)), 2):
        if i >= h:
            continue
        for z, a in (integral_bracket if ordinary else bracket)(t[i], t[j]):
            if j >= h:
                b = t[:i] + t[i + 1 : j] + (z,) + t[j + 1 :]
                c = (-1) ** (i + 1)
            else:
                b, c = insert(t[:i] + t[i + 1 : j] + t[j + 1 : h], z)
                if not c:
                    continue
                b = b + t[h:]
                c *= (-1) ** (i + j)
            out[b] += a * c
    if ordinary:
        return {x: a for x, a in out.items() if a}
    return {x: a % P for x, a in out.items() if a % P}


@lru_cache(40000)
def move_two(t, i, j, N):
    u, v, X = t
    out = Counter()
    if u == j and N != 1:
        out[(i, v, X)] += 1
    if v == j and N != 2:
        out[(u, i, X)] += 1
    for l, x in enumerate(X):
        for z, a in move_one(x, i, j):
            if l >= len(X) - 3:
                S = X[:l] + (z,) + X[l + 1 :]
                c = 1
            else:
                S, c = insert(X[:l] + X[l + 1 : -3], z)
                if not c:
                    continue
                S = S + X[-3:]
                c *= (-1) ** l
            out[u, v, S] += a * c
    return {t: a % P for t, a in out.items() if a % P}


exec(
    compile(
        code[code.index("def extra(") : code.index("def pair(")].replace(
            "X[:-1] if marked else X", "X[:-3]"
        ),
        str(src),
        "exec",
    ),
    d,
)
d.update(basis=two, boundary=bd, move=move_two)

d["marked"] = 3
assert __debug__


def marked_columns(h, s, first=9, show=False):
    top = D + h + 4
    L = []
    for q in range(3 * D + 1 - s - top, top + 1):
        C = []
        for u, v, w in states(h, s, q):
            if w[0] < first:
                continue
            x, z = cohom(h, w)
            if show and x:
                print(
                    "input block", h, s, q, u, v, w, len(two(h, w)), len(x), flush=True
                )
            C.extend((q, {(u, v, t): a for t, a in y.items()}) for y in x)
        if C:
            print("input", h, s, q, len(C), flush=True)
        L.extend(C)
    return L


def out_rows(h, s, r, floor):
    out = []
    for u, v, w in states(h + 1, s, r):
        if w[0] < floor:
            continue
        B = two(h, w)
        C = two(h + 1, w)
        rank0 = len(span(diff(h + 1, w)))
        rankm = len(span(diff(h, w)))
        print(
            "output",
            r,
            u,
            v,
            w,
            len(B),
            len(C),
            rankm,
            rank0,
            len(B) - rank0 - rankm,
            flush=True,
        )
        if not B:
            out.extend({(u, v, t): 1} for t in C)
        else:
            out.extend({(u, v, t): c for t, c in y.items()} for y in cohom(h + 1, w)[1])
    return out


def direct(s, floor, start=None, stop=None):
    X = marked_columns(3, s, 9, True)
    M = []
    if start is None:
        start = min(q for q, x in X) - 1
    if stop is None:
        stop = max(q for q, x in X)
    for r in range(start, stop + 1):
        Y = out_rows(3, s + 1, r, floor)
        A = [[0] * len(Y) for _ in X]
        for drop in (0, 1):
            project(
                Y, drop + 1, 1, [(x, 1, v) for (q, x), v in zip(X, A) if q == r + drop]
            )
        M.extend(map(list, zip(*A)))
        print("projected", r, len(Y), rank(M), len(X), flush=True)
    return X, M


from flint import fmpz_mat


@cache
def integral_vector(x):
    w, k = x
    v = [0, 0, 0]
    v[k] = 1
    if -1 not in w:
        assert w[2] == 0
        v[2] = -(w[k] + 1)
    return tuple(v)


@cache
def integral_bracket(x, y):
    w, z = x[0], y[0]
    p, q = integral_vector(x), integral_vector(y)
    u = sum(i * j for i, j in zip(p, z))
    v = sum(i * j for i, j in zip(q, w))
    vec = tuple(u * a - v * b for a, b in zip(q, p))
    wt = plus(w, z)
    if not any(vec):
        return ()
    assert min(wt) >= -1 and wt.count(-1) <= 1
    K = (wt.index(-1),) if -1 in wt else (0, 1)
    assert all(
        sum(vec[k] * integral_vector((wt, k))[j] for k in K) == vec[j] for j in AX
    )
    return tuple(((wt, k), vec[k]) for k in K if vec[k])


def exact(w):
    r = diff(4, w)
    T = two(3, w)
    n = len(T)
    if not n:
        return 0, 0, 0
    A = fmpz_mat(len(r), n)
    idx = {x: i for i, x in enumerate(T)}
    for i, t in enumerate(two(4, w)):
        line = {idx[y]: v for y, v in bd(t, True).items()}
        assert {j: v % P for j, v in line.items() if v % P} == r[i]
        for j, v in line.items():
            A[i, j] = v
    k = A.rank()
    assert k == len(span(r))
    return n, k, n - k


from linear import worker, solve, ker


def top_basis(w):
    T = two(3, w)
    n = len(T)
    dw = span(transpose(diff(3, w), len(two(2, w))))
    A = [{k: 1} for k in dw] + diff(4, w)
    V = ker(n, A, P)
    print("preserving", w, n, len(dw), n - len(dw) - len(V), len(V), flush=True)
    out = [{t: a for t, a in zip(T, x) if a} for x in V]
    for x in V:
        assert len(x) == n and not any(
            sum(x[i] * c for i, c in row.items()) % P for row in A
        )
    assert len(V) == 1
    return out


@cache
def induced(top, w):
    if w == top:
        return top_basis(w)
    if not multiplicity(top, w):
        return []
    out = []
    for i, j in ((1, 0), (2, 1)):
        prev = adj(w, j, i)
        src = induced(top, prev)
        if not src:
            continue
        col = [{} for _ in src]
        for t in two(3, w):
            values = move_two((9, 9, t), i, j, 0)
            if not values:
                continue
            for k, y in enumerate(src):
                z = sum(y.get(x, 0) * a for (_, _, x), a in values.items()) % P
                if z:
                    col[k][t] = z
        out.extend(c for c in col if c)
    return out


def frame_block(X, r, u, v, w, p):
    n = len(two(3, w))
    A = diff(4, w)
    C = two(4, w)
    rows = []
    active = [
        [(j, x) for j, (q, x) in enumerate(X) if q == r + drop] for drop in (0, 1)
    ]
    for t, row in zip(C, A):
        d0 = row.copy()
        for drop in (0, 1):
            if not active[drop]:
                continue
            z = d["extra"]((u, v, t), drop + 1, 1)
            for j, col in active[drop]:
                if a := pair(z, col):
                    d0[n + j] = a
        rows.append(d0)
    incoming = solve(p, len(two(2, w)), 0, diff(3, w))[0]
    rk, R = solve(p, n, len(X), rows)
    print(
        "project",
        r,
        u,
        v,
        w,
        len(rows),
        n,
        incoming,
        rk,
        n - rk - incoming,
        len(R),
        flush=True,
    )
    assert n == rk + incoming
    return R


def weight_four():
    X = marked_columns(3, 4, 9, True)
    assert len(X) == 24
    M = []
    with worker(P) as p:
        for r, j in ((12, 0), (13, 0), (14, 0), (12, 2), (12, 1)):
            u, v, w = list(states(4, 5, r))[j]
            M += frame_block(X, r, u, v, w, p)
            print("joint", rank(M), len(X), flush=True)
            if rank(M) == len(X):
                break
        p.stdin.close()
    assert rank(M) == len(X)
    return M


def highest_columns(top):
    s = sum(top)
    X = []
    bound = 0
    for q in range(3 * D + 1 - s - (D + 3 + 4), D + 3 + 5):
        for u, v, w in states(3, s, q):
            mult = multiplicity(top, w)
            if not mult:
                continue
            F = induced(top, w)
            print("input", q, u, v, w, len(F), mult, flush=True)
            assert len(F) >= mult
            bound += mult
            X.extend((q, {(u, v, t): a for t, a in y.items()}) for y in F)
    return X, bound


def weight_five(top):
    X, bound = highest_columns(top)
    print("input bound", bound, len(X), flush=True)
    M = []
    with worker(P) as p:
        for r, j in ((11, 0), (14, 0), (12, 0), (13, 0), (11, 2), (14, 1)):
            u, v, w = list(states(4, sum(top) + 1, r))[j]
            M += frame_block(X, r, u, v, w, p)
            print("joint", rank(M), bound, len(X), flush=True)
            if rank(M) >= bound:
                break
        p.stdin.close()
    assert rank(M) == bound == 8
    return M


if __name__ == "__main__":
    from base import ensure
    ensure()
    print("prime", P)
    for w in ((9, -2, -4), (9, -3, -3), (9, -1, -5), (9, 0, -6), (10, -3, -3)):
        print("exact", w, *exact(w))
    X, M = direct(3, 10)
    assert len(X) == 24 and rank(M) == 24
    weight_four()
    weight_five((10, -2, -3))
