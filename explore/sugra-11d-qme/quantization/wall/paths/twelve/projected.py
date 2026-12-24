"""Row projections for the ordinary one-box differential."""

import ctypes as ct
import subprocess
from collections import defaultdict
from functools import cache

import check as c
import numpy as np
from check import Hbasis, Hraise, add, clr, highest, nullspace
from flint import nmod_mat

from prepare import here


def reduced(x, N, tau):
    _, b, w, _, _, alpha, _, _, g, Hc, _, u = x
    mu = tuple(N - 3 - r for r in reversed(alpha))
    delta = tuple(i - j for i, j in zip(mu, tau))
    gaps = tuple(min(i - j, z) for i, j, z in zip(tau, tau[1:], delta[1:]))
    B = highest(b, w, delta, gaps)
    assert len(B) == sum((2 * k + 1) * z for k, z in Hc.items())
    K = {h[0] for h in B}

    @cache
    def C(i):
        t = {}
        for r, z in B[i][1].items():
            for s, a in clr(r):
                if s in K:
                    add(t, s, z * a)
        return t

    basis = []
    cols = []
    H = defaultdict(list)
    for y, k in Hbasis(g):
        H[-k].append(y)
    for i, (v, U, h) in enumerate(B):
        for y in H[h]:
            basis.append((i, y))
            vec = {(v, z): a for z, a in Hraise(y).items()}
            for r, a in C(i).items():
                add(vec, (r, y), a)
            cols.append(vec)
    out = [f for pivot, f in nullspace(cols)]
    assert len(out) == u
    return mu, B, basis, out


def compile_rows(path):
    global fetch
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++20",
            "-fPIC",
            "-shared",
            str(here / "rows.cpp"),
            "-o",
            str(path),
        ],
        check=True,
    )
    fetch = ct.CDLL(str(path))
    fetch.act.restype = fetch.flat.restype = None


def ptr(f):
    return ct.c_void_p(f.ctypes.data)


odd = np.array(c.odd, np.int32)
conv = np.full((96, 32), -1, np.int32)
for h in range(16, 96):
    a = []
    for i in range(3):
        for t, z in c.convert(h, i):
            a.extend([i, t, z])
    assert len(a) < 32
    conv[h, : len(a)] = a


def produce(x, N, tau, dim, check=False):
    _alpha, a, I = x[5:8]
    mu, B, basis, out = reduced(x, N, tau)
    n = len(next(iter(B[0][1])))
    assert n <= 10
    sizes = np.array([len(f) for _, f, _ in B], np.int32)
    src = np.empty((sum(map(int, sizes)), n + 1), np.uint16)
    j = 0
    for _, f, _ in B:
        b = list(f)
        src[j : j + len(f), :-1] = b
        src[j : j + len(f), -1] = list(f.values())
        j += len(f)
    rows = {}
    for r, h in enumerate(I):
        if h >= 7 or h + 1 in I or a[h // 2] != a[(h + 1) // 2]:
            continue
        row = h - r
        k = 4 - r
        J = I[:r] + (h + 1,) + I[r + 1 :]
        sign = (-1) ** sum(j - i for i, j in enumerate(I[: r + 1]))
        coef = np.array(
            [-pow(mu[j] - mu[k] + k - j - 1, -1, c.P) % c.P for j in range(k)], np.int32
        )
        W = np.empty((len(B), 3, dim), np.int32)
        fetch.act(
            n,
            k,
            c.P,
            dim,
            len(B),
            ptr(odd),
            ptr(conv),
            ptr(coef),
            ptr(sizes),
            ptr(src),
            ptr(W),
        )
        labels = []
        for i, y in basis:
            labels.append(
                [
                    (3 * i + a, c.code((), v) % dim, z)
                    for a in range(3)
                    for v, z in c.Hmap(y, row, a).items()
                ]
            )
        Z = []
        slices = []
        for f in out:
            for i, s in f.items():
                Z.extend((a, h, z * s * sign % c.P) for a, h, z in labels[i])
            slices.append(len(Z))
        assert len(Z) < 2**30
        cols = np.array(Z, np.int32)
        counts = np.array(slices, np.int32)
        A = np.empty((len(out), dim), np.int32)
        fetch.flat(c.P, dim, len(out), ptr(counts), ptr(cols), ptr(W), ptr(A))
        rows[J] = A
    if check:
        for i, (p, v) in enumerate(c.invariants(x, N, tau)):
            data = c.image(x, N, v)
            assert all(
                all(int(y) == data.get((J, l), 0) for l, y in enumerate(A[i]))
                for J, A in rows.items()
            ), c.show(x)
    c.highest.cache_clear()
    c.place.cache_clear()
    return rows


def linear_rank(X, N, tau, check=False):
    if not X:
        return 0
    D = 2039
    C = {}
    t = sum(x[-1] for x in X)
    j = 0
    for x in X:
        m = x[-1]
        for key, A in produce(x, N, tau, D, check).items():
            if key not in C:
                C[key] = np.zeros((t, D), np.int32)
            C[key][j : j + m] = A
        j += m
    if not C:
        return 0
    G = np.concatenate(list(C.values()), axis=1)
    return nmod_mat(G.tolist(), c.P).rank()
