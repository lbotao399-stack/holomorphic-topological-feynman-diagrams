"""Cup products and the other two rows of coadjoint cohomology."""

from collections import Counter
from functools import cache

from flint import nmod_mat

from active import K, active, extact, load_maps, make, pairrecords, productL, rc
from algebra import P, add, channels, passive, reduceq
from cup import descend, join, lift, matrices, offsets


def inds(X):
    r, n = X.rref()
    return [next(j for j in range(X.ncols()) if r[i, j]) for i in range(n)]


def choose(X, I):
    if not I:
        return nmod_mat(X.nrows(), 0, P)
    return nmod_mat([[int(X[i, j]) for j in I] for i in range(X.nrows())], P)


def initial():
    E2, E3, E4, E5, E6 = [matrices(f"E{j}.json") for j in range(2, 7)]
    H = {(2, 0, 0, 0, -1): nmod_mat([[1]], P)}
    for i, E0 in enumerate((E2, E3, E4), 2):
        H = descend(E0, matrices(f"K{i}.json"), H)
    out = {}
    for w, n in sorted(passive("fifth.log").items()):
        if w[0] > 6:
            continue
        b = make(w, 4, K(3), K(4), load_maps(4))
        c = make(w, 3, K(2), K(3), load_maps(3))
        assert b.ncols() == b.rank() + c.rank()
        if sum(w) == 6:
            C, r = lift(w, E4, E5, E6, H)
            assert r[0] - r[2] == K(6).get(w, 0)
        else:
            z = make(w, 5, K(4), K(5), load_maps(5))
            C, t = z.nullspace()
            assert n == t
            C = choose(C, list(range(t)))
        ix = [i - b.ncols() for i in inds(join([b, C])) if i >= b.ncols()]
        assert len(ix) == n
        out[w] = choose(C, ix)
    return out


def liftquad(g, w, path):
    f = g
    pre = len(next(iter(g)))
    for i, d in zip(path, (-1, 1, 1)):
        b = {i: f}
        x = w
        for j in range(i - d, -1 if d == 1 else 5, -d):
            z = Counter()
            c = -d * pow(d * (x[j] - x[i] + i - j) - 1, -1, P) % P
            for k, t in b.items():
                u, v = (k, j) if d > 0 else (j, k)
                for m, l in t.items():
                    for s, r in enumerate(m):
                        if s in (0, pre):
                            if r == u:
                                z[m[:s] + (v,) + m[s + 1 :]] -= c * l
                        elif r == v:
                            z[m[:s] + (u,) + m[s + 1 :]] += c * l
            if z:
                b[j] = {p: t % P for p, t in z.items() if t % P}
        f = {p + (j,): t for j, z in b.items() for p, t in z.items()}
        w = add(w, i, d)
    out = Counter()
    for x, t in f.items():
        for a, y in rc((x[0], *sorted(x[1:pre]))):
            for q, l in reduceq(*x[pre:]):
                out[q, a] += y * l * t
    return {p: t % P for p, t in out.items() if t % P}


@cache
def prec(V, w):
    basis = {}
    for u, zz in channels(V).items():
        for b, (j, _) in enumerate(active(u, w)):
            for a, (_, q) in enumerate(zz):
                z = extact(u, w, j, q)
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
    return basis


def convert(z, basis):
    x = {}
    while z:
        k = min(z)
        assert k in basis, k
        t = z[k]
        for i, val in basis[k][0].items():
            v = (z.get(i, 0) - val * t) % P
            if v:
                z[i] = v
            else:
                z.pop(i, None)
        for i, val in basis[k][1].items():
            x[i] = (x.get(i, 0) + val * t) % P
    return {k: v for k, v in x.items() if v}


K4 = K(4)
K5 = K(5)
A5 = load_maps(5)


def multiply(v, w, i):
    S, n = offsets(K4, v)
    T, m = offsets(K5, w)
    D = [[0] * n for _ in range(m)]
    path = channels(v)[w][i][0]
    for c, j in S:
        g = active(c, v)[j][1]
        z = liftquad(g, v, path)
        e = convert(z, prec(c, w))
        for (u, a, b), coef in e.items():
            M = A5.get((c, u, a))
            if M is None:
                continue
            r = T[u, b]
            t = S[c, j]
            for k, row in enumerate(M, r):
                for l, y in enumerate(row, t):
                    if y:
                        D[k][l] = (D[k][l] + coef * y) % P
    return nmod_mat(D, P) if m and n else nmod_mat(m, n, P)


def cupmaps(stage, H, F):
    B = {v: c.ncols() for v, c in H.items() if sum(v) == stage}
    targets = set()
    for v in B:
        for w in channels(v):
            if w[0] <= 6 and any(
                any(q in F for q in productL(w, e - stage))
                for e in range(max(8, stage + 2), 14)
            ):
                targets.add(w)
    C = {}
    maps = {}
    tot = 0
    for w in sorted(targets):
        M = make(w, 5, K4, K5, A5)
        N = make(w, 4, K(3), K4, load_maps(4))
        if M.ncols() - M.rank() - N.rank():
            assert w == (2, 2, 1, 1, 1) and M.ncols() - M.rank() - N.rank() == 3, (
                w,
                M.ncols(),
                M.rank(),
                N.rank(),
            )
        jobs = {}
        for v in B:
            for i in range(len(channels(v).get(w, ()))):
                jobs[v, w, i] = multiply(v, w, i) * H[v]
        if M.nrows() == 0 or not jobs:
            continue
        R = join([M, *jobs.values()])
        W, r = R.rref()
        k = r - M.rank()
        if not k:
            continue
        C[w] = k
        tot += k
        offset = M.ncols()
        for key, x in jobs.items():
            maps[key] = [
                [int(W[i, j]) for j in range(offset, offset + x.ncols())]
                for i in range(r - k, r)
            ]
            offset += x.ncols()
        print("cup", *w, M.nrows(), M.rank(), R.ncols() - M.ncols(), k, flush=True)
    return B, C, maps


def solve():
    H = initial()
    F = pairrecords()
    for j in [6, 7]:
        B, C, maps = cupmaps(j, H, F)
        print("stage", j, len(C), sum(C.values()), flush=True)
        for n in range(max(8, j + 2), 14):
            total = remaining = 0
            for w, f in F.items():
                if sum(w) != n:
                    continue
                M = make(w, 6, B, C, maps)
                t = M.ncols()
                if not t:
                    continue
                r = M.rank()
                total += f * t
                remaining += f * (t - r)
                print("active", j, *w, f, t, M.nrows(), r, t - r, flush=True)
            print("sum", j, n, total, remaining, flush=True)


if __name__ == "__main__":
    solve()
