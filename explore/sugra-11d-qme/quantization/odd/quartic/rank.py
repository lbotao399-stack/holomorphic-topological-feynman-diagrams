import json
import sys
from time import monotonic

import numpy as np
from flint import nmod_mat

P = 1009
start = monotonic()


def frombeta(w):
    return tuple(5 - x for x in w[::-1])


def matrices(h):
    with open(f"A{h}.log") as f:
        for s in f:
            a, *r = s.split()
            r = list(map(int, r))
            v = frombeta(r[:5])
            if a == "W":
                k = r[5]
                mat = nmod_mat([list(map(int, next(f).split())) for _ in range(k)], P)
                if mat.rank() != k:
                    raise RuntimeError((h, v))
                G = np.array(mat.inv().transpose().tolist(), np.int64)
                w = v
            elif a == "X":
                m = r[-1]
                mat = np.array(
                    [list(map(int, next(f).split())) for _ in range(m)], np.int64
                )
                yield (v, w, r[5]), mat @ G % P
            else:
                raise RuntimeError(s)


def forms(h):
    return {
        frombeta(t[:5]): t[-1]
        for s in open(f"t{h}")
        if (t := list(map(int, s.split())))
    }


def algebra(h):
    return {
        (tuple(v), tuple(w), i): np.array(A, np.int64)
        for v, w, i, A in json.load(open(f"K{h}.json"))
    }


def offsets(h):
    F = forms(h)
    z = algebra(h)
    B = {w: len(A) for (v, w, i), A in z.items()}
    m = 0
    C = {}
    for w, n in sorted(F.items()):
        r = n * B[w]
        C[w] = slice(m, m + r)
        m += r
    return C, m


def raw(h, partial=False):
    C, m = offsets(h - 1)
    D, n = offsets(h)
    out = np.zeros((m, n), dtype=np.uint16)
    R = algebra(h)
    total = 0
    for key, z in matrices(h):
        if key not in R:
            continue
        v, w, _ = key
        chunk = out[C[v], D[w]]
        new = np.kron(R[key].T, z)
        assert new.shape == chunk.shape
        chunk[:] = (chunk + new) % P
        total += 1
    assert partial or total == sum(v in C and w in D for v, w, i in R), (h, total)
    print("D", h, m, n, total, monotonic() - start, file=sys.stderr, flush=True)
    return out


def product(a, b):
    assert np.max(a) < P and np.max(b) < P and a.shape[1] * (P - 1) ** 2 < 2**52
    for i in range(0, a.shape[0], 120):
        x = np.array(a[i : i + 120], np.float64)
        for j in range(0, b.shape[1], 1500):
            y = x @ np.array(b[:, j : j + 1500], np.float64)
            if np.any(y != P * np.rint(y / P)):
                where = np.argwhere(y != P * np.rint(y / P))
                r, c = where[0]
                raise RuntimeError(
                    ("nonzero", i + r, j + c, int(y[r, c]) % P, len(where))
                )
    print("compose", a.shape, b.shape, monotonic() - start, file=sys.stderr, flush=True)


def rank(a, b=128):
    assert not np.any(a >= P)
    r = 0
    for i in range(0, len(a), b):
        z = a[i : i + b]
        k = len(z)
        if not np.any(z):
            continue
        piv = nmod_mat(z.tolist(), P)
        R, t = piv.rref(inplace=True)
        if t == 0:
            continue
        v = np.array(R.tolist(), np.int32)[:t].astype(np.float64)
        ix = (v != 0).argmax(axis=1)
        assert np.array_equal(v[:, ix], np.eye(t))
        for j in range(i + k, len(a), 640):
            block = a[j : j + 640]
            # binary64 is exact on the integer products and partial sums
            assert k * (P - 1) ** 2 + P < 2**52
            y = np.asarray(block[:, ix], np.float64) @ v
            y -= block
            y = P * np.rint(y / P) - y
            y[y < 0] += P
            block[:] = y
            assert not np.any(block[:, ix])
        r += t
        if i % 1024 == 0:
            print("panel", i, t, r, monotonic() - start, file=sys.stderr, flush=True)
    return r


def main():
    h = int(sys.argv[1])
    D = raw(h)
    if h > 4:
        product(raw(h - 1), D)
    print(h, *D.shape, rank(D), flush=True)


if __name__ == "__main__":
    main()
