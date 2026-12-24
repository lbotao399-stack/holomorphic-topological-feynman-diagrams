"""Symmetry on the two lowest momentum degrees."""

from functools import cache
from collections import Counter
from flint import nmod_mat
from transport import offsets, prod, make, decomp
from algebra import add, channels, P
from marked import forms, product, step


def dense(d):
    return [[int(x) for x in row] for row in d.tolist()]


def skew(v, u, w):
    # Both edges are multiplicity-free exterior pairs.
    assert len(forms(v, u)) == len(forms(u, w)) == 1
    _, raw = forms(v, u)[0]
    j, _ = forms(u, w)[0]
    row = add(w, j, -1)
    (k,) = [d for d in range(5) if row[d] != u[d]]
    assert row == add(u, k)
    tmp = step(row, j, step(u, k, raw, 0), 0)
    z = Counter()
    for (a, b, x, y), s in tmp.items():
        z[a, b, x, y] += s
        z[a, b, y, x] -= s
    return {t: n % P for t, n in z.items() if n % P}


@cache
def exchange(v, w):
    paths = [u for u in product(v, 1) if w in product(u, 1)]
    basis = [skew(v, u, w) for u in paths]
    idx = sorted(set().union(*basis))
    x = nmod_mat([[b.get(i, 0) for i in idx] for b in basis], P)
    y = nmod_mat([[b.get(i[2:] + i[:2], 0) for i in idx] for b in basis], P)
    assert x.rank() == x.nrows()
    piv = [next(i for i, v in enumerate(row) if v) for row in x.rref()[0].tolist()]
    xx = nmod_mat([[int(x[i, j]) for j in piv] for i in range(len(paths))], P)
    yy = nmod_mat([[int(y[i, j]) for j in piv] for i in range(len(paths))], P)
    z = yy * xx.inv()
    assert z * x == y and z * y == x
    return paths, dense(z)


def plusrel(vv, raw, cc, w, pp):
    # Project all (1 - transposition) columns after the first boundary.
    T, m = offsets(cc, w)
    V, n = offsets(raw, w)
    rel = [[0] * n for _ in range(m)]
    for v, num in vv.items():
        if not any(w in product(u, 1) for u in product(v, 1)):
            continue
        paths, z = exchange(v, w)
        for i, u in enumerate(paths):
            pstart = offsets(vv, u)[0][v, 0] + V[u, 0]
            for j, t in enumerate(paths):
                coef = (int(i == j) - z[i][j]) % P
                if not coef or t not in cc:
                    continue
                k = offsets(vv, t)[0][v, 0]
                d = pp[t]
                for iy in range(cc[t]):
                    for ix in range(num):
                        rel[T[t, 0] + iy][pstart + ix] = coef * int(d[iy, k + ix]) % P
    return nmod_mat(rel, P) if m and n else nmod_mat(m, n, P)


def quotient(test, base, n0=None, first=None):
    kk, mm = base
    label = 1 if first is None else 2
    h = test.h
    K = {j: {} for j in range(h + 2)}
    R = {j: {} for j in K}
    Pj = {j: {} for j in K}
    Sj = {j: {} for j in K}
    for j in K:
        for w, n in test.terms(kk[j], 1, label).items():
            R[j][w] = n
            if first is None:
                b = make(w, kk[j - 1], kk[j], mm[j]) if j else nmod_mat(n, 0, P)
            else:
                b = plusrel(n0[j], first[0][j], kk[j], w, first[1][j])
            assert b.nrows() == n
            d, s, p = decomp(b, nmod_mat(0, n, P), n)
            if d:
                assert not (p * b).rank()
                K[j][w] = d
                Sj[j][w] = s
                Pj[j][w] = p
        print("reduced", label, j, sum(R[j].values()), sum(K[j].values()), flush=True)
    out = {j: {} for j in range(1, h + 2)}
    for j in range(h + 1):
        for v in K[j]:
            for w, arr in channels(v).items():
                if w not in K[j + 1]:
                    continue
                t = Pj[j + 1][w].ncols()
                for i in range(len(arr)):
                    a = prod(base, v, w, j, i, Sj[j][v], t)
                    out[j + 1][v, w, i] = dense(Pj[j + 1][w] * a)
        print("action", label, j, len(out[j + 1]), flush=True)
    return (K, out), (R, Pj)


def symmetric(test, base):
    first, b = quotient(test, base)
    return quotient(test, first, base[0], b)[0]
