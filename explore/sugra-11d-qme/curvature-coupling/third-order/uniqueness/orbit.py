"""Exact positive-jet homology test at principal weight 15. See orbit.md."""

import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from itertools import combinations_with_replacement as combrep
from math import gcd
from pathlib import Path


def mul(C, D):
    Z = Counter()
    for (x, y, z), v in C.items():
        for (a, b, c), w in D.items():
            Z[x + a, y + b, z + c] += w * v
    return Z


def mon(*t):
    return Counter({tuple(t): 1})


def minus(C, D):
    E = C.copy()
    E.subtract(D)
    return E


def power(X, k, sign=1):
    V = [mon(0, 0, 0)] + [Counter() for i in range(k)]
    for w in X:
        for i in range(k) if sign == 1 else reversed(range(k)):
            V[i + 1].update(mul(V[i], mon(*w)))
    return V


SL3 = [(1, 0), (0, 1), (-1, -1)]
U = [(i, -j, -k) for i in (1, -1) for j, k in SL3]
A = [(0, i - r, j - s) for (i, j), (r, s) in product(SL3, repeat=2)][1:]
SU = power(U, 15)
SA = power(A, 9)
EU = power([(-i, -j, -k) for i, j, k in U], 6, -1)
W = minus(mon(0, 0, 0), mon(2, 0, 0))
for i, j in [(0, 1), (1, 2), (0, 2)]:
    W = mul(
        W, minus(mon(0, 0, 0), mon(0, SL3[i][0] - SL3[j][0], SL3[i][1] - SL3[j][1]))
    )


@cache
def plane(n, r):
    """Exterior character via the Newton identity."""
    if n < 0 or r < 0:
        return Counter()
    if not n:
        return mon(0, 0, 0) if r == 0 else Counter()
    X = Counter()
    for i in range(1, n + 1):
        for j in range(1, r + 1):
            V = Counter((i * k, 0, 0) for k in range(-j - 2, j + 3, 2))
            R = mul(plane(n - i, r - i * j), V)
            if i % 2:
                X.update(R)
            else:
                X.subtract(R)
    assert all(v % n == 0 and v >= 0 for v in X.values())
    return Counter({k: v // n for k, v in X.items() if v})


P = Counter([(1, 0, 0), (-1, 0, 0)])


@cache
def bal(n, r):
    """Kernel of both plane translations."""
    X = plane(n, r).copy()
    X.subtract(mul(plane(n, r - 1), P))
    X.update(plane(n, r - 2))
    if n == 1 and r == 2:
        X.update(Counter([(i, 0, 0) for i in (-2, 0, 2)]))
    assert all(v >= 0 for v in X.values()), (n, r, X)
    return +X


@cache
def mix(u, c, a):
    """At d>=0, SL3 invariants of SL2 highest weight d."""
    V = mul(W, EU[a])
    Y = mul(V, SA[c])
    C = Counter()
    for (x, y, z), v in SU[u].items():
        for j in range(-32, 33):
            C[j] += v * Y[-j - x, -y, -z]
    return C


@cache
def count(n, u, c, a, r):
    return sum(v * mix(u, c, a)[k[0]] for k, v in bal(n, r).items())


def may(m, b):
    for n in range(1, m + 1):
        for u in range(m - n + 1):
            c = m - n - u
            a = u + 3 * c - 9 + 3 * b
            r = b + 3 + c
            if 0 <= a <= 6 and r >= max(n, 2 * n - 4):
                assert (
                    2 * r + u + c - a == 15 - b
                    and 3 * r + u - a == 18
                    and r + 2 * n <= 32
                )
                V = count(n, u, c, a, r)
                if V:
                    yield n, u, c, a, r, V


# U, traceless matrix units, and duals in this order
def act(g, h):
    p, q = divmod(g, 3)
    if h == 0:  # E12 on the two
        if g in range(3, 6):
            yield g - 3, 1
        if g in range(15, 18):
            yield g + 3, -1
        return
    if h == 3:  # shear, answer among the first and exterior letters
        if g in range(6, 14):
            i = p - 2
            for j in range(2):
                yield 3 * j + q, 15 + 3 * j + i, 3
                if i == q:
                    for k in range(3):
                        yield 3 * j + k, 15 + 3 * j + k, -1
        return
    i, j = h - 1, h
    if g < 6:
        if q == i:
            yield g + 1, -1
    elif g >= 15:
        if q == j:
            yield g - 1, 1
    else:

        def unit(i, j, s):
            if i == j == 2:
                yield 6, -s
                yield 10, -s
            else:
                yield 6 + 3 * i + j, s

        if p - 2 == j:
            yield from unit(i, q, 1)
        if q == i:
            yield from unit(p - 2, j, -1)


def action(word):
    X = Counter()
    for i, g in enumerate(word):
        left = word[:i] + word[i + 1 :]
        for h in range(3):
            for z, s in act(g, h):
                if z >= 15 and z in left:
                    continue
                Y = tuple(sorted((*left, z)))
                X[h, Y] += s * (-1) ** (int(z >= 15) * abs(i - Y.index(z)))
        for z, t, s in act(g, 3):
            if t in left:
                continue
            Y = tuple(sorted((*left, z, t)))
            X[3, Y] += s * (-1) ** sum(15 <= v < t for v in left)
    return {k: v for k, v in X.items() if v}


weights = (
    U
    + [(0, x - a, y - b) for x, y in SL3 for a, b in SL3][:-1]
    + [(0, 0, 0)]
    + [(-i, -j, -k) for i, j, k in U]
)


@cache
def lists(kind, size):
    itr, g = (
        (combrep, range(6)),
        (combrep, range(6, 14)),
        (combinations, range(15, 21)),
    )[kind]
    X = defaultdict(list)
    for z in itr(g, size):
        w = tuple(sum(weights[i][j] for i in z) for j in range(3))
        X[w].append(z)
    return X


def cols(u, c, a, d):
    for (x, y, z), B in lists(0, u).items():
        for (i, j, k), T in lists(2, a).items():
            for Q in lists(1, c).get((d - x - i, -y - j, -z - k), ()):
                for v, f in product(B, T):
                    yield v + Q + f


# Row blocks for the three raising operators precede the shear.
# Count the extra pivots from the shear after projecting to the joint kernel.
def pivot(X, D):
    while X:
        k = min(X)
        g = gcd(*X.values())
        if g > 1:
            X = {j: v // g for j, v in X.items()}
        if k not in D:
            D[k] = X
            return True
        t, u = X[k], D[k][k]
        if u != 1:
            X = {j: u * v for j, v in X.items()}
        for j, w in D[k].items():
            v = X.get(j, 0) - t * w
            if v:
                X[j] = v
            elif j in X:
                del X[j]
    return False


@cache
def getrank(u, c, a, d):
    if (
        min(a, u, c - 1, 5 - a) < 0
        or not mix(u, c, a)[d]
        or not mix(u + 1, c - 1, a + 1)[d]
    ):
        return 0
    D = {}
    tot = 0
    for z in cols(u, c, a, d):
        tot += 1
        pivot(action(z), D)
    nr = sum(h == 3 for h, w in D)
    assert tot - len(D) + nr == mix(u, c, a)[d], (
        u,
        c,
        a,
        d,
        tot,
        len(D),
        nr,
        mix(u, c, a)[d],
    )
    return nr


def final(m, b):
    for n, u, c, a, r, V in may(m, b):
        Y = bal(n, r)
        data = []
        for d in range(32):
            z = Y[d, 0, 0] - Y[d + 2, 0, 0]
            if z and mix(u, c, a)[d]:
                f = mix(u, c, a)[d]
                left = getrank(u - 1, c + 1, a - 1, d)
                right = getrank(u, c, a, d)
                assert f >= left + right
                data.append((d, z, f, left, right))
        assert V == sum(v * w for _, v, w, _, _ in data)
        yield (n, u, c, a, r), sum(v * (w - l - s) for _, v, w, l, s in data), data


def higher_exterior(m, b):
    # Terms with no plane letters and j=1,2 or one plane letter and j=1.
    for n, j in [(0, 1), (0, 2), (1, 1)]:
        for c in range(m - n + 1):
            u = m - n - c
            a = u + 3 * c - 9 - 3 * j + 3 * b
            r = b + 3 - 2 * j + c
            if 0 <= a <= 6 and r == n:
                assert 2 * r + u + c + j - a == 15 - b and 3 * (r + j) + u - a == 18
                degree = 2 if n else int(j == 1)
                assert mix(u, c, a)[degree] == 0
                yield [n, j, u, c, a, r]


def certify():
    from positive import compute

    check = compute()
    stored = json.loads(Path(__file__).with_name("positive.json").read_text())
    assert json.loads(json.dumps(check["grouped"])) == stored["grouped"]
    report = []
    for m in range(8, 16):
        raw = check["grouped"][m]
        e = sum(t * (-1) ** i for i, t in enumerate(raw))
        tab = []
        for b in range(1, len(raw)):
            edge = list(higher_exterior(m, b))
            rows = list(final(m, b))
            tab.append(
                {
                    "b": b,
                    "excluded": edge,
                    "blocks": rows,
                    "left": sum(z for _, z, _ in rows),
                }
            )
        edge_zero = []
        if m == 8:
            edge_zero = list(final(m, 0))
            assert all(row[0][3] == 6 or not row[1] for row in edge_zero)
        if 8 <= m <= 10:
            assert not any(k[3] == 0 for k in may(m, 0))
            list(higher_exterior(m, 0))
        left = [t["left"] for t in tab]
        assert left == (
            [2, 2] if m == 8 else [2, 1] if m == 9 else [1] if m == 10 else []
        ) + [0] * max(0, len(raw) - 1 - (2 if m < 10 else int(m == 10)))
        zero = e + sum(t * (-1) ** i for i, t in enumerate(left))
        assert zero == [83, 431, 1055, 1442, 1185, 579, 157, 20][m - 8]
        ranks = [raw[0] - zero]
        if m >= 10:
            for i, t in enumerate(left):
                ranks.append(raw[i + 1] - t - ranks[-1])
            assert ranks[-1] == 0
        report.append(
            {
                "m": m,
                "cost": raw,
                "euler": e,
                "degree_zero": zero,
                "ranks": ranks[:-1] if m >= 10 else ranks[:1],
                "arity_eight_edge": edge_zero,
                "positive": tab,
            }
        )
    return report


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
