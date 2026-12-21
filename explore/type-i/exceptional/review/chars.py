"""Independent E8 character calculation by separate symmetric and exterior powers."""

import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, prod
from pathlib import Path

C = [[2 * int(i == j) for j in range(8)] for i in range(8)]
for i, j in [(i, i + 1) for i in range(6)] + [(2, 7)]:
    C[i][j] = C[j][i] = -1


def refl(v, i):
    return tuple(a - b * v[i] for a, b in zip(v, C[i]))


roots = set(map(tuple, C))
todo = list(roots)
while todo:
    v = todo.pop()
    for i in range(8):
        w = refl(v, i)
        if w not in roots:
            roots.add(w)
            todo.append(w)
assert len(roots) == 240
one = {(0,) * 8: 1}


@lru_cache(None)
def adams(v, p):
    out = defaultdict(int)
    out[v] = 8
    for alpha in roots:
        w = tuple(x + 1 + p * y for x, y in zip(v, alpha))
        s = 1
        while min(w) < 0:
            if 0 in w:
                break
            i = w.index(min(w))
            w = refl(w, i)
            s = -s
        if 0 not in w:
            out[tuple(x - 1 for x in w)] += s
    return {x: y for x, y in out.items() if y}


def powers(base, n, exterior=False):
    polys = [base]
    for j in range(1, n + 1):
        acc = defaultdict(int)
        for p in range(1, j + 1):
            sign = -1 if exterior and p % 2 == 0 else 1
            for v, m in polys[j - p].items():
                for w, k in adams(v, p).items():
                    acc[w] += sign * k * m
        assert all(x >= 0 and x % j == 0 for x in acc.values())
        polys.append({v: k // j for v, k in acc.items() if k})
    return polys


@lru_cache(None)
def pleth(seq):
    if not seq:
        return one
    d = seq[-1]
    return powers(pleth(seq[:-1]), abs(d), d < 0)[-1]


@lru_cache(None)
def inv(seq):
    # split as evenly as possible in ordinary degree
    cut = min(
        product([0, 1], repeat=len(seq)),
        key=lambda z: abs(sum((2 * d - 1) * abs(t) for d, t in zip(z, seq))),
    )
    a, b = [pleth(tuple(t for d, t in zip(cut, seq) if d == s)) for s in [0, 1]]
    return sum(x * b.get(k, 0) for k, x in a.items())


@lru_cache(None)
def target(a, b, c, k, t):
    u = k - 2 * t
    z = 0
    for v in range(u + 1):
        for w in range(u - v + 1):
            d = u - v - w
            sym = [a - w - d - t, b - v - d - t, c - v - w - t, t]
            if min(sym) < 0:
                continue
            q = [m for m in sym + [-v, -w, -d] if m]
            z += inv(tuple(sorted(q)))
    return z


def high(f, shape, k, t):
    a, b, c = shape

    def g(i, j, l):
        if min(i, j, l) < 0:
            return 0
        return f(i, j, l, k, t)

    return (
        g(a, b, c)
        + g(a + 1, b + 1, c - 2)
        + g(a + 2, b - 1, c - 1)
        - g(a + 1, b - 1, c)
        - g(a, b + 1, c - 1)
        - g(a + 2, b, c - 2)
    )


def shapes():
    for i in range(6):
        for j in range(i + 1):
            for l in range(j + 1):
                yield i, j, l


def target_counts():
    z = {}
    for shape in shapes():
        for k in range(1 + sum(shape[1:])):
            for t in range(1 + k // 2):
                z[shape, k, t] = high(target, shape, k, t)
    return z


if __name__ == "__main__":
    z = target_counts()
    print(
        "target",
        len(z),
        sum(z.values()),
        [
            sum(x for (s, j, t), x in z.items() if s == (5, 5, 5) and j == k)
            for k in range(11)
        ],
    )


def index(a, b, c, k, t):
    return a + (b << 4) + (c << 8) + (k << 12) + (t << 16)


def weight(i):
    return (i & 15) + ((i >> 4) & 15) + ((i >> 8) & 15)


def legal(i):
    return not (i & 0x888) and weight(i) <= 15


def odd(i):
    return i & 4096


def words():
    # numbers of X_1, X_2, X_3, U_23, U_31, U_12 and T
    for t in range(6):
        for u in range(8 - t):
            for v in range(8 - t - u):
                for w in range(8 - t - u - v):
                    k = u + v + w + 2 * t
                    budget = 15 - 2 * (u + v + w) - 3 * t
                    for a in range(min(7 - v - w - t, budget) + 1):
                        for b in range(min(7 - u - w - t, budget - a) + 1):
                            for c in range(min(7 - u - v - t, budget - a - b) + 1):
                                m = (a, b, c, u, v, w, t)
                                if sum(m) == 0:
                                    continue
                                yield (
                                    index(
                                        a + v + w + t,
                                        b + u + w + t,
                                        c + u + v + t,
                                        k,
                                        t,
                                    ),
                                    m,
                                )


def lie_dim(m):
    n = sum(m)
    u = sum(m[3:6])
    s = 0
    for d, mu in [(1, 1), (2, -1), (3, -1), (5, -1), (6, 1), (7, -1)]:
        if gcd(*m) % d:
            continue
        s += (
            (-1) ** ((d - 1) * (u // d))
            * mu
            * factorial(n // d)
            // prod(factorial(x // d) for x in m)
        )
    assert s >= 0 and s % n == 0
    return s // n


def slots(g, maxdeg):
    # generating product of exterior and symmetric powers by signed weight
    s = [Counter() for _ in range(maxdeg + 1)]
    s[0][0] = 1
    for q, mul in sorted(g.items(), key=lambda pair: -weight(pair[0])):
        j = weight(q)
        if not mul:
            continue
        for n in range(maxdeg - 1, -1, -1):
            if n + j > 15:
                continue
            for r in range(1, min((15 - n) // j, maxdeg - n) + 1):
                d = comb(mul, r) if odd(q) else comb(mul + r - 1, r)
                if not d:
                    continue
                for p, y in s[n].items():
                    if weight(p) + j * r <= 15 and legal(p + q * r):
                        s[n + r][p + q * r] += y * d
    return s


def times(a, b):
    out = Counter()
    for p, x in a.items():
        for q, y in b.items():
            if weight(p) + weight(q) <= 15 and legal(p + q):
                out[p + q] += x * y
    return out


def collect(s):
    out = Counter()
    for p in s:
        out.update(p)
    return out


def source_counts():
    v, l = Counter(), Counter()
    for p, m in words():
        l[p] += lie_dim(m)
        if sum(m) == 1:
            v[p] += 1
    c = v.copy()
    forest = None
    h = slots(l, 7)
    for i in range(1, 8):
        c.update(times(v, h[i]))
        c.subtract(h[i])
        assert min(c.values()) >= 0
        c = +c
        if i == 1:
            forest = collect(slots(c, 7))
    octics = times(c, forest)
    return [
        lambda a, b, c, k, t, d=D: d[index(a, b, c, k, t)] for D in (forest, octics)
    ]


def compare(target_table):
    metric, octic = source_counts()
    inputs = json.loads(
        (Path(__file__).resolve().parents[1] / "octic.json").read_text()
    )
    sizes = {a: len(d) for a, (v, d) in inputs.items()}
    assert len(sizes) == 36
    for k in [0, 1]:
        weights = [(5, 5, 5), (6, 5, 4), (6, 6, 3), (7, 4, 4), (7, 5, 3)]
        for name, f in [("target", target), ("metric", metric), ("octic", octic)]:
            x = [f(*q, k, 0) for q in weights]
            z = x[0] - 2 * x[1] + x[2] + x[3] - x[4]
            assert z == high(f, (5, 5, 5), k, 0)
            print(k, name, x, z)
    diff = {}
    n = 0
    for (s, k, t), d in target_table.items():
        x, y = high(metric, s, k, t), high(octic, s, k, t)
        assert x >= 0 and y >= 0
        key = "".join(map(str, (*s, k, t)))
        assert y == sizes.get(key, 0)
        n += y
        if d != x + y:
            diff[s, k, t] = (d, x, y)
    print("all differences", diff, "octic total", n)
    assert diff == {((5, 5, 5), 0, 0): (188, 174, 13)} and n == 282


if __name__ == "__main__":
    compare(z)
