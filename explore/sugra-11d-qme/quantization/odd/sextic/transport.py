"""Successive one-form filtrations of the quadratic transport complex."""

from collections import Counter, defaultdict
from functools import cache

from algebra import P, channels
from flint import nmod_mat

from marked import basis, interchange, make, offsets, product


def getcols(X, ii):
    return (
        nmod_mat([[int(X[i, j]) for j in ii] for i in range(X.nrows())], P)
        if ii and X.nrows()
        else nmod_mat(X.nrows(), len(ii), P)
    )


def join(A, B):
    assert A.nrows() == B.nrows()
    if not A.ncols():
        return B
    if not B.ncols():
        return A
    if not A.nrows():
        return nmod_mat(0, A.ncols() + B.ncols(), P)
    return nmod_mat([a + b for a, b in zip(A.tolist(), B.tolist())], P)


@cache
def ident(n):
    return nmod_mat([[int(i == j) for j in range(n)] for i in range(n)], P)


def piv(X):
    R, n = X.rref()
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(n)]


def decomp(b, c, n):
    assert b.nrows() == n == c.ncols() and not (c * b).rank()
    k = c.rank()
    t = b.rank()
    d = n - k - t
    if d == 0:
        return d, None, None
    C = getcols(b, piv(b))
    if k:
        Z, r = c.nullspace()
        C = join(C, getcols(Z, list(range(r))))
    B = join(C, ident(n))
    V = getcols(B, piv(B))
    assert V.ncols() == n
    section = getcols(V, list(range(t, t + d)))
    pi = getcols(V.inv().transpose(), list(range(t, t + d))).transpose()
    assert pi * section == ident(d)
    return d, section, pi


def prod(base, v, w, j, i, section, r):
    kk, mm = base
    S, t = offsets(kk[j], v)
    U, h = offsets(kk[j + 1], w)
    assert h == r
    if not h:
        return nmod_mat(0, section.ncols(), P)
    D = [[0] * t for _ in range(r)]
    for a, c in S:
        for (y, b, d), z in interchange(a, v, w, c, i).items():
            H = mm[j + 1].get((a, y, b))
            if H is None:
                continue
            for ix, row in enumerate(H, U[y, d]):
                for iy, q in enumerate(row, S[a, c]):
                    if q:
                        D[ix][iy] = (D[ix][iy] + z * q) % P
    return nmod_mat(D, P) * section


class Labelled:
    def __init__(self, h, target, count):
        self.h = h
        self.target = target
        self.count = count

    def allowed(self, l, w):
        # Each of the remaining r hooks adds one horizontal strip and one box.
        r = self.count - l
        if any(i > j for i, j in zip(w, self.target)):
            return False
        if sum(self.target) - sum(w) < 2 * r:
            return False
        if sum(max(0, self.target[i + r] - w[i]) for i in range(5 - r)) > r:
            return False
        return bool(r) or w == self.target

    def terms(self, B, m, l):
        out = Counter()
        for v, n in B.items():
            for w, k in product(v, m).items():
                if self.allowed(l, w):
                    out[w] += k * n
        return out

    @staticmethod
    def arrows(base, m, j, w, n):
        kk, mm = base
        b = make(w, kk[j - 1], kk[j], mm[j]) if j else nmod_mat(n, 0, P)
        c = make(w, kk[j], kk[j + 1], mm[j + 1]) if m > 1 else nmod_mat(0, n, P)
        assert n == b.nrows() == c.ncols() and not (c * b).rank()
        return b, c

    def trim(self, base, m, l, known):
        kk, mm = base
        h = self.h
        T = {j: {} for j in range(h + 2)}
        ss = {}
        pp = {}
        for j in range(h + 1):
            for w, n in self.terms(kk[j], m, l).items():
                if j == h and w not in known:
                    continue
                b, c = self.arrows(base, m, j, w, n)
                d, section, projection = decomp(b, c, n)
                if d:
                    assert not (c * section).rank() and not (projection * b).rank()
                    T[j][w] = d
                    ss[j, w] = section
                    pp[j, w] = projection
        assert T[h] == known
        out = {j: {} for j in range(1, h + 2)}
        for j in range(h):
            for v in T[j]:
                for w, arr in channels(v).items():
                    if w not in T[j + 1]:
                        continue
                    t = pp[j + 1, w].ncols()
                    for i in range(len(arr)):
                        A = prod(base, v, w, j, i, ss[j, v], t)
                        out[j + 1][v, w, i] = [
                            [int(z) for z in row] for row in (pp[j + 1, w] * A).tolist()
                        ]
        # In the last degree only the span of products modulo boundaries is needed.
        jobs = defaultdict(list)
        for v in T[h]:
            for w, arr in channels(v).items():
                if self.allowed(l, w):
                    for i in range(len(arr)):
                        jobs[w].append((v, w, i))
        for w, keys in jobs.items():
            b = make(w, kk[h], kk[h + 1], mm[h + 1])
            if not b.nrows():
                continue
            r0 = b.rank()
            if r0 == b.nrows():
                continue
            y = [prod(base, v, w, h, i, ss[h, v], b.nrows()) for v, w, i in keys]
            C = nmod_mat(
                [r for a in [b, *y] for r in a.transpose().tolist()], P
            ).transpose()
            R, t = C.rref()
            if t == r0:
                continue
            T[h + 1][w] = t - r0
            col = b.ncols()
            for k, z in zip(keys, y):
                out[h + 1][k] = [
                    [int(R[i, c]) for c in range(col, col + z.ncols())]
                    for i in range(r0, t)
                ]
                col += z.ncols()
        return T, out

    def step(self, base, path=()):
        l = len(path) + 1
        kk, _ = base
        h = self.h
        for m in range(1, max(self.target[0] + 1 - v[-1] for v in kk[h])):
            C = self.terms(kk[h], m, l)
            if not C:
                continue
            S = {}
            incoming = outgoing = 0
            for w, n in C.items():
                b, c = self.arrows(base, m, h, w, n)
                i, r = b.rank(), c.rank()
                incoming += i
                outgoing += r
                if n > i + r:
                    S[w] = n - i - r
            idx = ",".join(map(str, (*path, m)))
            print(
                "stage",
                h,
                idx,
                len(C),
                sum(C.values()),
                incoming,
                outgoing,
                sum(S.values()),
            )
            if S:
                assert l < self.count
                B = self.trim(base, m, l, S)
                print("module", h, idx, *[sum(B[0][j].values()) for j in range(h + 2)])
                self.step(B, (*path, m))
                del B
            if l <= 2:
                basis.cache_clear()
