"""The two endpoint tests in the marked translation quotient."""

import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb
from pathlib import Path
from random import Random

import numpy as np
from flint import nmod_mat

P = int(sys.argv[1]) if len(sys.argv) == 2 else 1009
assert P in (1009, 1013)
rng = Random(364)
axes = range(4)


def rand():
    roots = [rng.randrange(P) for _ in axes][:3]
    return roots + [-sum(roots) % P]


samples = np.array(
    [rand() for _ in range(14)]
    + [[1, 1, -1, -1], [-2, -1, 1, 2]]
    + [[-1, j, -j, 1] for j in range(12)],
    dtype=np.int64,
)


def sign(a):
    return (-1) ** sum(b > c for i, c in enumerate(a) for b in a[:i])


@cache
def det(a):
    return sign(a) if len(set(a)) == 4 else 0


@cache
def exp(e):
    v = np.ones(len(samples), dtype=np.int64)
    for j, k in enumerate(e):
        for _ in range(k):
            v = v * samples[:, j] % P
    return v


@cache
def pol(a):
    v = np.ones(len(samples), dtype=np.int64)
    for i in a:
        v = v * (samples**i % P).sum(axis=1) % P
    return v


def layouts(t, p):
    for a in sorted(set(permutations(t))):
        if sorted(a[:p]) == list(a[:p]) and sorted(a[p:]) == list(a[p:]):
            yield a


@cache
def tests(t, p):
    v = []
    for layout in layouts(t, p):
        for z in product(*(combinations_with_replacement(axes, s) for s in layout)):
            if sorted(sum(z, ())) != sorted(list(axes) * 2):
                continue
            if (
                list(z[:p]) != sorted(z[:p], key=lambda s: (len(s), s))
                or list(z[p:]) != sorted(z[p:], key=lambda s: (len(s), s))
                or len(set(z[:p])) < p
            ):
                continue
            v.append(z)
    return v


@cache
def result(t, p):
    return [
        (pi, sign(pi[:p]))
        for a in permutations(range(p))
        for b in permutations(range(p, len(t)))
        for pi in [a + b]
        if tuple(t[i] for i in pi) == t
    ]


@cache
def leg(f, w, p, idx):
    C = Counter()
    for pi, s in result(f, p):
        for m in product(*(set(permutations(w[i])) for i in pi)):
            ds = sum(m, ())
            u = tuple(ds[i] for i in idx)
            h = det(u[:4]) * det(u[4:])
            if h:
                C[ds] += h * s
    return [(k, v) for k, v in C.items() if v]


def column(t, p, f, e, key, c):
    w = tests(t, p)
    col = np.zeros((len(w), len(samples)), dtype=np.int64)
    for i, v in enumerate(w):
        if tuple(map(len, v)) != f:
            continue
        for legs, sg in leg(f, v, p, key):
            power = [0] * 4
            for j, h in zip(legs, e):
                power[j] += h
            col[i] += sg * exp(tuple(power))
    return col * pol(c) % P


def image(t, p, H):
    w = tests(t, p)
    end = tests(t, p + 1)
    index = {v: i for i, v in enumerate(w)}
    D = np.zeros((len(end), len(samples), H.shape[2]), dtype=np.int64)
    for k, v in enumerate(end):
        for i in range(p + 1):
            u = (
                v[:i]
                + v[i + 1 : p + 1]
                + tuple(sorted(v[p + 1 :] + (v[i],), key=lambda s: (len(s), s)))
            )
            D[k] += (-1) ** i * H[index[u]] * samples[:, v[i]].sum(axis=1)[:, None]
    return D % P


def outgoing(t, H):
    w = tests(t, 3)
    if len(t) == 4:
        D = image(t, 3, H).reshape(-1, H.shape[2])
        v = ((0, 2), (0, 3), (1, 2), (1, 3))
        insertion = sum(
            (-1) ** i * H[w.index(v[:i] + v[i + 1 :] + (v[i],)), 14] for i in axes
        )
        return np.vstack([D, insertion % P])
    assert t == (2, 3, 3)
    M = nmod_mat([[pow(t, j, P) for j in range(12)] for t in range(12)], P).inv()
    v = H[w.index(((0, 3), (0, 2, 2), (1, 1, 3))), 15]
    u = H[w.index(((0, 3), (0, 1, 3), (1, 2, 2))), 16:]
    return np.stack(
        [v, np.array(list(map(int, (M * nmod_mat(u.tolist(), P)).tolist()[1])))]
    )


# Exact coefficient of det^2 on the horizontal four-space.
def weights(n):
    for v in combinations_with_replacement(axes, n):
        yield tuple(v.count(i) for i in axes)


def plus(x, y):
    return tuple(i + j for i, j in zip(x, y, strict=True))


def minus(x, y):
    return tuple(i - j for i, j in zip(x, y, strict=True))


def matrix_weights():
    # sl4 has three zero weights.
    v = list(weights(1))
    adj = [minus(x, y) for x in v for y in v][1:]
    a = [Counter() for _ in range(12)]
    a[0][0, 0, 0, 0] = 1
    for w in adj:
        for i in range(1, 12):
            for e, m in a[i - 1].items():
                a[i][plus(e, w)] += m
    return a[11]


def dimension(t, adj):
    a = Counter({(0, 0, 0, 0): 1})
    for s, m in Counter(t[:3]).items():
        ext = Counter(
            tuple(map(sum, zip(*v, strict=True))) for v in combinations(weights(s), m)
        )
        c = Counter()
        for u, n in a.items():
            for v, d in ext.items():
                c[plus(u, v)] += n * d
        a = c
    if len(t) > 3:
        c = Counter()
        for v in weights(t[-1]):
            for u, n in a.items():
                c[plus(u, v)] += n
        a = c
    D = 0
    for h in permutations(axes):
        w = tuple(2 + k - h[k] for k in axes)
        D += sign(h) * sum(m * adj[minus(w, u)] for u, m in a.items())
    return D


def matrix(V):
    return nmod_mat((V % P).tolist(), P)


def run():
    adj = matrix_weights()
    assert sum(adj.values()) == comb(25, 11)
    blocks = defaultdict(list)
    for row in Path(__file__).with_name("top.in").read_text().splitlines():
        slots, *rest = row.split()
        p = int(slots)
        f, e, key, c = (tuple(map(int, word.strip("-"))) for word in rest)
        t = tuple(sorted(f))
        assert t in [(2, 2, 2, 2), (2, 2, 4), (2, 3, 3)]
        assert p in (2, 3) and f in layouts(t, p)
        assert sorted(key) == list(range(8)) and len(e) == 8
        assert max(e) <= 3 and all(2 <= k <= 4 for k in c)
        assert sum(e) + sum(c) == 8 + p
        blocks[t, p].append(column(t, p, f, e, key, c))
    assert len(blocks) == 5
    for t in [(2, 2, 2, 2), (2, 2, 4), (2, 3, 3)]:
        d = dimension(t, adj)
        C = np.stack(blocks[t, 2], 2)
        D = image(t, 2, C)
        r = matrix(D.reshape(-1, D.shape[-1])).rank()
        assert r == D.shape[-1]
        text = "".join(map(str, t))
        print(text, "dimension", d, "incoming", r)
        if t == (2, 2, 4):
            assert r == d == 53
            continue
        assert not outgoing(t, D).any()
        H = np.stack(blocks[t, 3], 2)
        L = outgoing(t, H)
        assert matrix(L).rank() == d - r == H.shape[-1]
        if t == (2, 2, 2, 2):
            assert matrix(L[:-1]).rank() == 21
            print("linear", 21, "with Euler insertion", 22)
        else:
            print("value and derivative", matrix(L).rank())
    print("prime", P)


if __name__ == "__main__":
    run()
