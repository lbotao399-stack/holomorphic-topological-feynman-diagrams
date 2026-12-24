"""One marked vector. Work throughout on leading coefficients of highest tensors."""

import json
from collections import Counter
from functools import cache
from itertools import pairwise, product
from pathlib import Path

from flint import nmod_mat

from algebra import P, add, channels, indices, put, qs, qt, reduceq, weight


def vertical(v):
    for i in range(5):
        if i < 4 and v[i] == v[i + 1]:
            continue
        yield add(v, i, -1)


def horizontal(v, k):
    for q in product(*(range(min(k, x - y) + 1) for x, y in pairwise(v))):
        if sum(q) <= k:
            yield weight(v, (k - sum(q), *q))


@cache
def productL(v, m):
    a = Counter(x for q in vertical(v) for x in horizontal(q, m))
    a.subtract(horizontal(v, m - 1))
    assert not -a
    return +a


def pairrecords():
    a = {}
    for line in Path("terms.log").read_text().splitlines():
        t = list(map(int, line.split()))
        w = tuple(t[1:6])
        a[w] = t[6]
    return a


def K(n):
    return {tuple(m): len(A) for v, m, i, A in json.load(open(f"K{n}.json"))}


def load_maps(n):
    return {(tuple(v), tuple(w), i): M for v, w, i, M in json.load(open(f"K{n}.json"))}


@cache
def rc(q):
    i, *p = q
    if not i and not p[0]:
        return tuple(((s, *sorted((*p[1:], s))), -1) for s in range(1, 5))
    return ((q, 1),)


def act(z, j, k, f, c, pre):
    # Q is an optional three-index prefix.
    for x, b in f.items():
        for s, i in enumerate(x):
            if s == 0 and pre:
                if i == j:
                    z[(k,) + x[1:]] -= b * c
            elif i == k:
                y = x[:s] + (j,) + x[s + 1 :]
                z[y[:pre] + tuple(sorted(y[pre:]))] += b * c


def extend1(w, i, d, f, pre):
    b = {i: f}
    for j in range(i - d, -1 if d == 1 else 5, -d):
        z = Counter()
        den = d * (w[j] - w[i] + i - j) - 1
        c = -d * pow(den, -1, P) % P
        for k, t in b.items():
            act(z, k if d > 0 else j, j if d > 0 else k, t, c, pre)
        if z:
            b[j] = {x: y % P for x, y in z.items() if y % P}
    z = Counter()
    for j, t in b.items():
        for x, a in t.items():
            r = x[:pre]
            if d > 0:
                z[r + tuple(sorted(x[pre:] + (j,)))] += a
            else:
                for v, y in rc((j,) + x[pre:]):
                    z[r + v] += a * y
    if pre:
        zz = Counter()
        for x, b in z.items():
            if pre == 3:
                for k, y in reduceq(*x[:pre]):
                    zz[qs[k] + x[pre:]] += y * b
            else:
                for k, y in rc((x[0], *sorted(x[1:pre]))):
                    zz[k + x[pre:]] += y * b
        z = zz
    return {x: y % P for x, y in z.items() if y % P}


def extact(v, w, i, raw=None):
    t = add(w, i)
    m = tuple(x - y for x, y in zip(t, v))
    if raw is None:
        g = {tuple(a for a, k in enumerate(m) for _ in range(k)): 1}
        return extend1(t, i, -1, g, 0)
    g = {qs[j]: x for j, x in raw.items()}
    a = v
    for k in reversed(indices):
        for _ in range(m[k]):
            g = extend1(a, k, 1, g, 3)
            a = add(a, k)
    z = extend1(t, i, -1, g, 3)
    return {(qt[x[:3]], x[3:]): b for x, b in z.items()}


@cache
def active(v, w):
    b = {}
    out = []
    for i in indices:
        t = add(w, i)
        if i and t[i] > t[i - 1]:
            continue
        if min(x - y for x, y in zip(t, v)) < 0 or any(x < y for x, y in zip(v, t[1:])):
            continue
        z = extact(v, w, i)
        if put(Counter(z), b):
            out.append((i, z))
    assert len(out) == productL(v, sum(w) - sum(v) + 1)[w], (v, w)
    return out


def bracket(z):
    out = Counter()
    for (i, *m), wt0 in z.items():
        for a, u in enumerate(m):
            l = m[:a] + m[a + 1 :]
            for s in indices:
                # p_active(u_quadratic) * u_active
                for b, v in enumerate(l):
                    r = l[:b] + l[b + 1 :]
                    if b < a:
                        continue
                    for k, x in reduceq(s, u, v):
                        for actq, y in rc((i, *sorted((*r, s)))):
                            out[k, actq] += wt0 * x * y
                # - p_quadratic(u_active) * u_quadratic
                for k, x in reduceq(i, s, u):
                    for actq, y in rc((s, *l)):
                        out[k, actq] -= wt0 * x * y
    return {k: x % P for k, x in out.items() if x % P}


def project(V, w):
    # Form matrix of channels, solve for active bracket.
    basis = {}
    aa = active(V, w)
    if not aa:
        return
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
    for c, (_, zz) in enumerate(aa):
        z = bracket(zz)
        x = {}
        while z:
            k = min(z)
            assert k in basis, (V, w, c, k)
            t = z[k]
            for i, val in basis[k][0].items():
                v = (z.get(i, 0) - val * t) % P
                if v:
                    z[i] = v
                else:
                    z.pop(i, None)
            for i, val in basis[k][1].items():
                x[i] = (x.get(i, 0) + val * t) % P
        for (u, a, b), val in x.items():
            if val:
                yield c, u, a, b, val


def make(w, j, old, new, maps):
    def offsets(B):
        z = {}
        n = 0
        for v, m in B.items():
            for b in range(len(active(v, w))):
                z[v, b] = n
                n += m
        return z, n

    S, n = offsets(old)
    T, m = offsets(new)
    D = [[0] * n for _ in range(m)]
    for v in old:
        if (v, 0) not in S:
            continue
        for c, u, a, b, x in project(v, w):
            A = maps.get((v, u, a))
            if not A:
                continue
            r = T[u, b]
            t = S[v, c]
            for i, row in enumerate(A, r):
                for l, y in enumerate(row, t):
                    if y:
                        D[i][l] = (D[i][l] + x * y) % P
    return nmod_mat(D, P) if m and n else nmod_mat(m, n, P)


def main():

    F = pairrecords()
    K4, K5, K6 = map(K, [4, 5, 6])
    A5 = load_maps(5)
    A6 = load_maps(6)
    for n in reversed(range(7, 15)):
        count = 0
        tot = 0
        for w in sorted(v for v in F if sum(v) == n):
            B = make(w, 5, K4, K5, A5)
            C = make(w, 6, K5, K6, A6)
            assert not (C * B).rank(), w
            i = B.rank()
            j = C.rank()
            m = C.ncols()
            h = m - i - j
            if not m:
                continue
            print(n, *w, F[w], B.ncols(), m, C.nrows(), i, j, h, flush=True)
            count += F[w] * h
            tot += F[w] * m
        print("sum", n, count, tot, flush=True)


if __name__ == "__main__":
    main()
