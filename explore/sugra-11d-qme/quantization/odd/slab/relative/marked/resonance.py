"""Relative torus-invariant weight-ten cohomology on regular simple spectra."""

from itertools import combinations, combinations_with_replacement, permutations
from collections import Counter, defaultdict
from functools import cache
from math import gcd

import numpy as np
from flint import nmod_mat


@cache
def parts(n, l, m):
    if not l:
        return [()] if n == 0 else []
    return [(i,) + a for i in range(m, n // l + 1) for a in parts(n - i, l - 1, i)]


perms = tuple(permutations(range(5)))


def labels(m):
    return sorted({v for a in parts(m, 5, -1) if a[1] >= 0 for v in permutations(a)})


def proj(v):
    a, b, c, d, e = v
    return a - e, b - e, c - e, d - e


def norm(v):
    g = gcd(*v)
    if g == 0:
        return ()
    if next(x for x in v if x) < 0:
        g = -g
    return tuple(x // g for x in v)


def wedge(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (
        a * f - b * e,
        a * g - c * e,
        a * h - d * e,
        b * g - c * f,
        b * h - d * f,
        c * h - d * g,
    )


def dual(P, V):
    a, b, c, d, e, f = P
    s, t, u, v = V
    return (
        d * v - e * u + f * t,
        -b * v + c * u - f * s,
        a * v - c * t + e * s,
        -a * u + b * t - d * s,
    )


def plane_orbit(P):
    a, b, c, d, e, f = P
    mat = [
        [0, a, b, c, 0],
        [-a, 0, d, e, 0],
        [-b, -d, 0, f, 0],
        [-c, -e, -f, 0, 0],
        [0, 0, 0, 0, 0],
    ]

    def qp(p):
        i, j, k, l, m = p

        def v(i, j):
            return mat[i][j] + mat[j][m] + mat[m][i]

        return norm((v(i, j), v(i, k), v(i, l), v(j, k), v(j, l), v(k, l)))

    return {qp(p) for p in perms}


def in_planes(lines, planes):
    x = np.array([z[:4] for z in lines])
    r = np.zeros(len(lines), dtype=bool)
    for a, b, c, d, e, f in planes:
        mat = np.array([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])
        r |= ((x @ mat) == 0).all(axis=1)
    return [z for z, t in zip(lines, r) if not t]


bad = {
    norm(proj(v))
    for a in [(0, 0, 0, 0, 1), (-1, 0, 0, 0, 1), (0, 0, 0, 1, 1)]
    for v in permutations(a)
}
L = {t: [v for v in labels(t) if norm(proj(v)) not in bad] for t in range(1, 5)}
A = sorted(set(tuple(sorted(v)) for k in range(1, 4) for v in L[k]))


def plane(a, b):
    return norm(wedge(proj(a), proj(b)))


def allowed(z):
    return z and all(any(dual(z, v)) for v in bad)


def enum():
    planes = set()
    for a in A:
        for t in L:
            for b in L[t]:
                z = plane(a, b)
                if allowed(z):
                    planes.add(min(plane_orbit(z)))
    print(len(planes), "planes")
    lines = set()
    for z in planes:
        for t in L:
            for v in L[t]:
                vec = dual(z, proj(v))
                if all(vec):
                    h = tuple(sorted((*vec, -sum(vec))))
                    if 0 in h or len(set(h)) < 5:
                        continue
                    if set(h) & {-x for x in h}:
                        continue
                    h = norm(h)
                    lines.add(min(h, tuple(-x for x in reversed(h))))
    print(len(lines), "lines", flush=True)
    return sorted(planes), sorted(lines)


vv = [v for t in range(1, 11) for v in labels(t)]
vva = np.array(vv)
vp = np.array(list(map(proj, vv)))


def get(z):
    if len(z) == 6:
        a, b, c, d, e, f = z
        mat = np.array([[0, f, -e, d], [-f, 0, c, -b], [e, -c, 0, a], [-d, b, -a, 0]])
        j = ((vp @ mat) == 0).all(axis=1)
    elif len(z) == 4:
        j = np.array([not any(wedge(proj(v), z)) for v in vv])
    else:
        j = (vva @ np.array(z)) == 0
    return [vv[i] for i in np.nonzero(j)[0]]


def groups(v):
    ix = {x: i for i, x in enumerate(v)}

    def rec(i, q):
        if q in ix and ix[q] >= i:
            yield (q,)
        t = sum(q)
        for j in range(i, len(v)):
            u = v[j]
            if sum(u) * 2 > t:
                break
            for l in rec(j, tuple(a - b for a, b in zip(q, u))):
                yield (u,) + l

    return list(rec(0, (2,) * 5))


P = 1009


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def generators(v):
    if -1 in v:
        j = v.index(-1)
        yield j, tuple(int(i == j) for i in range(5))
    else:
        for j in range(1, 5):
            z = [0] * 5
            z[j] = 1
            z[0] = -(v[j] + 1) * pow(v[0] + 1, -1, P) % P
            yield j, tuple(z)


class Algebra:
    def __init__(self, groups):
        modes = sorted({v for g in groups for v in g})
        self.r = 0
        self.reps = {}
        self.inv = {}
        self.b = defaultdict(list)
        self.weights = []
        for v in modes:
            self.reps[v] = []
            for j, w in generators(v):
                self.reps[v].append((self.r, w))
                self.inv[v, j] = self.r
                self.r += 1
                self.weights.append(v)
        r = self.r
        for g in groups:
            if len(g) < 2:
                continue

            def rec(counter, p, w):
                if not counter:
                    if 2 <= p <= 4:
                        self.b[len(w), p].append(tuple(sorted(w)))
                    return
                v, n = counter[0]
                reps = [i for i, c in self.reps[v]]
                for i in range(min(len(reps), n, 4 - p) + 1):
                    for x in combinations(reps, i):
                        for y in combinations_with_replacement(
                            [j + r for j in reps], n - i
                        ):
                            rec(counter[1:], p + i, w + x + y)

            rec(list(Counter(g).items()), 0, ())
        self.idx = {x: i for b in self.b.values() for i, x in enumerate(b)}
        self.br = defaultdict(list)
        for v in modes:
            for w in modes:
                t = add(v, w)
                if t not in self.reps:
                    continue
                for i, x in self.reps[v]:
                    for j, y in self.reps[w]:
                        a, b = dot(x, w), dot(v, y)
                        for k in range(5):
                            at = self.inv.get((t, k))
                            if at is None:
                                continue
                            z = (b * x[k] - a * y[k]) % P
                            if z:
                                if i < j:
                                    self.br[at].append((z, i, j))
                                self.br[at + r].append((z, i, j + r))

    def mat(self, l, p):
        r = self.r
        M = nmod_mat(len(self.b[l + 1, p + 1]), len(self.b[l, p]), P)
        for i, w in enumerate(self.b[l, p]):
            for j, g in enumerate(w):
                s = (-1) ** min(j, p)
                for k, x, y in self.br[g]:
                    z = w[:j] + (x, y) + w[j + 1 :]
                    X = [u for u in z if u < r]
                    if len(set(X)) < len(X):
                        continue
                    t = sum(1 for n, v in enumerate(X) for q in X[:n] if q > v)
                    h = self.idx[tuple(sorted(z))]
                    M[h, i] = (int(M[h, i]) + (-1) ** t * k * s) % P
        return M

    def deficit(self):
        data = []
        for l, p in sorted(self.b):
            if p != 3:
                continue
            M = self.mat(l - 1, 2)
            N = self.mat(l, 3)
            assert not (N * M).rank()
            data.append((l, len(self.b[l, p]), M.rank(), N.rank()))
        return sum(n - i - o for _, n, i, o in data), data


def verify(zs):
    failures = []
    active = 0
    for z in zs:
        g = groups(get(z))
        if not any(len(w) >= 3 for w in g):
            continue
        x = Algebra(g)
        deficit, rank = x.deficit()
        active += 1
        if deficit:
            failures.append(z)
            print(z, deficit, rank)
    print("tested, with length at least 3, unresolved:", len(zs), active, len(failures))
    return failures


if __name__ == "__main__":
    hyperplanes = sorted({norm(proj(a)) for a in A})
    assert not verify(hyperplanes)
    planes, lines = enum()
    exc = verify(planes)
    assert len(exc) == 13
    allp = set.union(*map(plane_orbit, exc))
    lines = in_planes(lines, allp)
    fail = verify(lines)
    assert len(fail) == 104

    def no_quadratic(spectrum):
        return all(
            x not in (2 * y, -2 * y, y + z) for x, y, z in permutations(spectrum, 3)
        )

    allowed_planes = []
    for z in exc:
        if not any(
            not any(dual(z, proj(v)))
            for t in [(-1, 0, 0, 0, 2), (-1, 0, 0, 1, 1), (-1, 0, 1, 1, 1)]
            for v in permutations(t)
        ):
            allowed_planes.append(z)
    assert not allowed_planes
    print(
        "residual spectra without quadratic or -2 resonances:",
        [z for z in fail if no_quadratic(z)],
    )
