"""Cup products on the two higher layers, paired with actual Lie derivatives."""

import json
import os
from pathlib import Path

import numpy as np
from flint import nmod_mat

from active import K, active, load_maps, make, pairrecords
from algebra import P
from cup import join, offsets
from rank import matrices as allterms
from secondary import A5, K4, K5, channels, convert, initial, liftquad, multiply, prec

K6 = K(6)
A6 = load_maps(6)


def multiply6(v, w, i):
    S, n = offsets(K5, v)
    T, m = offsets(K6, w)
    D = [[0] * n for _ in range(m)]
    path = channels(v)[w][i][0]
    for c, j in S:
        g = active(c, v)[j][1]
        z = liftquad(g, v, path)
        e = convert(z, prec(c, w))
        for (u, a, b), coef in e.items():
            M = A6.get((c, u, a))
            if M is None:
                continue
            r = T[u, b]
            t = S[c, j]
            for k, row in enumerate(M, r):
                for l, y in enumerate(row, t):
                    if y:
                        D[k][l] = (D[k][l] + coef * y) % P
    return nmod_mat(D, P) if m and n else nmod_mat(m, n, P)


def transport(n, H):
    cwd = Path.cwd()
    os.chdir("upper")
    ops = dict(allterms(n))
    os.chdir(cwd)
    F = pairrecords()
    S = {}
    total = 0
    for v, c in H.items():
        d = F[v] * c.ncols()
        S[v] = slice(total, total + d)
        total += d
    rows = []
    for w in sorted({w for v, w, i in ops}):
        if n == 77:
            D = make(w, 5, K4, K5, A5)
            C = make(w, 4, K(3), K4, load_maps(4))
            mul = multiply
        else:
            D = make(w, 6, K5, K6, A6)
            C = make(w, 5, K4, K5, A5)
            mul = multiply6
        r = D.rank()
        k = D.ncols() - r - C.rank()
        if k:
            if n == 79 and w == (5, 1, 1, 1, 1):
                print("skip", *w, k, flush=True)
                continue
            assert n == 78 and w == (4, 2, 1, 1, 0) and k == 3, (n, w, k)
        if not D.nrows():
            continue
        jobs = {}
        width = D.ncols()
        for key in ops:
            v, t, i = key
            if t != w:
                continue
            jobs[key] = mul(v, w, i) * H[v]
        temp = join([D, *jobs.values()])
        Z, a = temp.rref()
        block = np.zeros(((a - r) * F[w], total), dtype=np.int64)
        for key, M in jobs.items():
            v, t, i = key
            u = M.ncols()
            cols = np.array(
                [[int(Z[p, q]) for q in range(width, width + u)] for p in range(r, a)],
                np.int64,
            ).reshape(a - r, u)
            if a > r:
                block[:, S[v]] += np.kron(cols, ops[key].T)
            width += u
        rows.append(block % P)
        print(
            "probe", n, *w, F[w], D.nrows(), D.ncols(), r, a - r, len(block), flush=True
        )
        prec.cache_clear()
    out = np.concatenate(rows, axis=0)
    print("total", n, total, len(out), nmod_mat(out.tolist(), P).rank(), flush=True)
    r = nmod_mat(out.tolist(), P).rank()
    assert (total, len(out), r) == {
        77: (1, 47, 1),
        78: (188, 5855, 187),
        79: (3, 108, 3),
    }[n]
    if n == 78:
        value = ops[(5, 1, 1, 1, -1), (4, 2, 1, 1, 0), 0]
        assert value.shape == (1, 1) and value[0, 0] != 0


def run():
    H = initial()
    u = (5, 1, 1, 1, -2)
    transport(77, {u: H[u]})
    u = (2, 2, 1, 1, 1)
    w = (4, 2, 1, 1, 0)
    M = multiply(u, w, 0)
    assert len(channels(u)[w]) == 1
    transport(79, {w: M * H[u]})
    C = {
        tuple(v): nmod_mat(x, P) for v, x in json.loads(Path("cubic.json").read_text())
    }
    assert len(C) == 15
    transport(78, C)


if __name__ == "__main__":
    run()
