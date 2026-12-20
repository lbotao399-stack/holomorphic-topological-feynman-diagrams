"""SL(3) matrix letters, graded classical vertex, ordered two-vertex contraction."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import comb, factorial

from flint import ctx, fmpq
from flint import fmpq_mat as Mat

if not __debug__:
    raise ValueError("Use Python without -O")
ctx.threads = 1

# Certificate coefficients in the public LS rational chart.
rho = fmpq(12345, 678)
he = fmpq(4321, 97)
coeff = {"b": -1, "g": -1, "w": 1, "r": 1, "h": 1}

E = [(i, j) for i in range(3) for j in range(3) if i != j]


def unit(i, j):
    M = Mat(3, 3)
    M[i, j] = 1
    return M


def coords(A):
    return [A[i, j] for i, j in E] + [A[0, 0], -A[2, 2]]


def model():
    t = [unit(i, j) for i, j in E] + [unit(0, 0) - unit(1, 1), unit(1, 1) - unit(2, 2)]
    C = [[] for _ in t]
    D = [[] for _ in t]
    for i, j in product(range(8), repeat=2):
        A = t[i] * t[j]
        B = t[j] * t[i]
        H = A + B
        for a in range(3):
            H[a, a] -= sum((A[r, r] + B[r, r]) for r in range(3)) / 3
        for a, X in enumerate(coords(A - B)):
            if X:
                C[a].append((i, j, X))
        for a, X in enumerate(coords(H)):
            if X:
                D[a].append((i, j, X))
    return t, C, D


t, C, D = model()


def odd(g):
    return 384 <= g < 768 or g >= 896


def kind(code):
    typ = code // 8
    if typ < 96:
        return (typ % 3 + 3 * (typ // 48), typ % 48 // 3)
    if typ < 112:
        return 6, typ - 96
    return 7, typ - 111


def code(f, s, i=0):
    if f < 6:
        return 8 * (f % 3 + 48 * (f // 3) + 3 * s) + i
    if f == 6:
        return 8 * (96 + s) + i
    return 8 * (111 + s) + i


def raw(f, k):
    """Two-letter terms at a cubic endpoint, with the vertex sign applied by coeff."""
    for i, j, v in C[k]:
        yield 7, i, f, j, v if f != 7 else v / 2, "g"
        if f == 6:
            for m in range(3):
                yield m, i, m + 3, j, v, "b"
        if 3 <= f < 6:
            yield (f + 1) % 3, i, (f + 2) % 3, j, v, "w"
    if 3 <= f < 6:
        for i, j, v in D[k]:
            yield (f + 1) % 3, i, (f + 2) % 3, j, v * rho, "r"
            yield f - 3, i, f - 3, j, v * he / 2, "h"


def ordered(w):
    odds = [g for g in w if odd(g)]
    if len(set(odds)) != len(odds):
        return None, 0
    return tuple(sorted(w)), (-1) ** sum(
        x > y for j, x in enumerate(odds) for y in odds[j + 1 :]
    )


@cache
def split(s):
    return [
        (p + 4 * q, s - p - 4 * q, comb(s % 4, p) * comb(s // 4, q))
        for p in range(s % 4 + 1)
        for q in range(s // 4 + 1)
    ]


@cache
def moves(f):
    a, s = kind(f)
    r = f % 8
    out = defaultdict(fmpq)
    for u, i, v, j, z, key in raw(a, r):
        for p, q, b in split(s):
            if (u == 7 and p == 0) or (v == 7 and q == 0):
                continue
            w, a1 = ordered((code(u, p, i), code(v, q, j)))
            if a1:
                out[(w, key)] += z * a1 * b
    return [(w, z, key) for (w, key), z in out.items() if z]


def q0(P):
    out = defaultdict(fmpq)
    for w, z in P.items():
        s = 1
        for k, g in enumerate(w):
            for pair, v, key in moves(g):
                mult = coeff.get(key, 0)
                if not mult:
                    continue
                u, b = ordered(w[:k] + pair + w[k + 1 :])
                if b:
                    out[u] += z * (v * (s * b * mult))
            if odd(g):
                s = -s
    return {w: z for w, z in out.items() if z}


dual = [
    [(2, 1)],
    [(4, 1)],
    [(0, 1)],
    [(5, 1)],
    [(1, 1)],
    [(3, 1)],
    [(6, fmpq(2, 3)), (7, fmpq(1, 3))],
    [(6, fmpq(1, 3)), (7, fmpq(2, 3))],
]


def parity(f):
    return 3 <= f < 6 or f == 7


def theta(f):
    return (1, 1, 1, 2, 2, 2, 3, 0)[f]


@cache
def legs(index):
    f, i = divmod(index, 8)
    out = defaultdict(fmpq)
    for x, a, y, b, v, key in raw(f, i):
        value = v * coeff[key]
        out[(x, a, y, b)] += value
        out[(y, b, x, a)] += value * (-1 if parity(y) and parity(x) else 1)
    by = defaultdict(list)
    for (x, a, y, b), v in out.items():
        if v:
            by[x, a].append((y, b, v))
    return by


@cache
def internal(left, r):
    f, g = left // 8, r // 8
    if theta(f) + theta(g) < 3:
        return ()
    out = defaultdict(fmpq)
    for (x, a), lst in legs(left).items():
        y = (3, 4, 5, 0, 1, 2, 7, 6)[x]
        for b, k in dual[a]:
            other = legs(r).get((y, b))
            if not other:
                continue
            s = (
                (-1 if x < 6 else 1)
                * (-1 if parity(y) and not parity(f) else 1)
                * (-1 if parity(f) and not parity(g) else 1)
            )
            for u, i, c in lst:
                for v, j, d in other:
                    out[u, i, v, j] += s * k * c * d
    return tuple((tuple(t), v) for t, v in out.items() if v)


@cache
def current(p, q):
    """The serialized determinant uses fast then slow array slots. See derivation.md."""
    table = defaultdict(fmpq)
    for u, r, m in split(p):
        for v, s, n in split(q):
            a = u % 4 + u // 4
            b = v % 4 + v // 4
            e = (r % 4 + r // 4) + (s % 4 + s // 4)
            sc = fmpq(
                m * n * factorial(a) * factorial(b) * factorial(e),
                factorial(a + b + e + 2),
            )
            for x, y, j in split(u + v):
                table[x + r + 1, y + s + 4] += sc * j
                table[x + r + 4, y + s + 1] -= sc * j
    return tuple((i, j, v) for (i, j), v in table.items() if v)


@cache
def qm(g, h):
    f, s = kind(g)
    u, t = kind(h)
    out = defaultdict(fmpq)
    for (a, i, b, j), v in internal(8 * f + g % 8, 8 * u + h % 8):
        for x, y, m in current(s, t):
            pair, sign = ordered((code(a, x, i), code(b, y, j)))
            if sign:
                out[pair] += v * m * sign
    return tuple((pair, v) for pair, v in out.items() if v)


def q1(P):
    """Direct ordered triangle, summing both choices for the first spoke."""
    out = defaultdict(fmpq)
    for w, v in P.items():
        s = 1
        for k, g in enumerate(w):
            z = 1
            for j, h in enumerate(w):
                if j != k and (move := qm(g, h)):
                    sign = s * z * (-1 if j < k and odd(h) and odd(g) else 1)
                    a, b = sorted((k, j))
                    rest = w[:a] + w[a + 1 : b] + w[b + 1 :]
                    for pair, c in move:
                        word, e = ordered(pair + rest)
                        if e:
                            out[word] += v * c * (sign * e)
                if odd(h):
                    z = -z
            if odd(g):
                s = -s
    return {w: v / 2 for w, v in out.items() if v}


def derivative(P):
    """Translation in the first component. Every jet stays inside the printed array."""
    out = defaultdict(fmpq)
    for word, z in P.items():
        for j, g in enumerate(word):
            species, index = kind(g)
            assert index // 4 < 3
            h = code(species, index + 4, g % 8)
            w, sign = ordered(word[:j] + (h,) + word[j + 1 :])
            if sign:
                out[w] += z * sign
    return {w: v for w, v in out.items() if v}


def declare_sector(P):
    sectors = set()
    for w in P:
        assert ordered(w) == (w, 1)
        f, s = zip(*(kind(i) for i in w), strict=True)
        assert all(code(g, t, i % 8) == i for i, g, t in zip(w, f, s, strict=True))
        sectors.add(
            (
                sum(map(theta, f)),
                sum(map(charge, f)) % 3,
                sum(a // 4 for a in s),
                sum(a % 4 for a in s),
                len(w),
            )
        )
    assert len(sectors) == 1
    return next(iter(sectors))


def charge(f):
    return (0, 1, 2, 0, 2, 1, 0, 0)[f]


def gauge(C, m, p):
    table = defaultdict(list)
    for k, rows in enumerate(C):
        for i, j, x in rows:
            if i == m:
                table[k].append((j, x))
    out = defaultdict(fmpq)
    for w, x in p.items():
        for i, f in enumerate(w):
            for j, z in table[f % 8]:
                g = f - f % 8 + j
                if odd(g):
                    if g != f and g in w:
                        continue
                    s = sum(odd(k) and min(f, g) < k < max(f, g) for k in w) % 2
                else:
                    s = 0
                out[tuple(sorted((*w[:i], g, *w[i + 1 :])))] += x * z * (-1) ** s
    return sum(bool(x) for x in out.values())
