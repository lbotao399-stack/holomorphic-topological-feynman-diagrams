"""Conformal-star elimination and the product integrals of cube 298."""

from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import chain
from math import factorial
from pathlib import Path
import gzip, json, sys
from time import monotonic
from pivot import K, P, Q, terms
from cube_lift import raise4, triangle
import symmetric as sy

ep = sy.ep
star = ep.star
START = monotonic()


def report(*args):
    print(round(monotonic() - START, 2), *args, file=sys.stderr, flush=True)


def prepare(*, signed=False):
    streams = {h: gzip.open(f"path{h}.raw.gz", "wt", compresslevel=2) for h in range(8)}
    classes = Counter()
    for t, c in terms():
        if not all(sum(t[k] > 0 for k in K[q] if k >= 0) == 4 for q in [0, 2]):
            continue
        assert t[1] == 0 and t[2] == 0
        assert t[K[1][4]] in ((-1, 0) if signed else (0,))
        p = (t[K[2][3]], t[K[2][4]], t[K[2][5]], t[K[2][6]])
        r = -t[K[1][2]]
        g = t[K[1][3]]
        w = t[0]
        L = [t[K[0][j]] for j in (4, 5, 6)]
        z = [t[K[1][j]] for j in (4, 5, 6)]
        B = [t[K[3][j]] for j in (4, 5, 6)]
        for inc, shift, m in raise4(p, r):
            h = g - inc[0]
            assert h >= 0
            l = tuple(j - k for j, k in zip(z, inc[1:]))
            a = shift[0]
            R = shift[1:]
            assert sum(L) + w == 16 and sum(l) + w + h == 16 and sum(B) + a + h == 16
            ord1 = [d + max(0, k + w - 8) for d, k in zip(l, L)]
            ord2 = [d + max(0, k + a - 8 - r) for d, k in zip(B, R)]
            margin = min(
                [8 - d for d in ord1 + ord2]
                + [16 - h - d - k for d, k in zip(ord1, ord2)]
            )
            assert margin > 0
            order = sorted(range(3), key=lambda j: (ord2[j], L[j], l[j], R[j], B[j]))
            i, j, k = order
            left = L[i], L[j], w, l[i], l[j]
            right = R[i], R[j], a, B[i], B[j], r
            classes[h, margin] += 1
            streams[h].write(",".join(map(str, left + right)) + " " + str(c * m) + "\n")
    for f in streams.values():
        f.close()
    return sorted([*k, v] for k, v in classes.items())


def expand(t, x, alive):
    arms = {j: t[K[x][j]] for j in alive if j != x}
    while len(arms) > 5:
        z = next(j for j, a in arms.items() if a == 0)
        del arms[z]
    for move, k in triangle(arms):
        u = list(t)
        for e, d in move.items():
            u[P.index(e)] += d
        yield tuple(u), Q(k.numerator, k.denominator)


all_nodes = list(range(7))


def joined(t, q, h):
    return tuple(t[K[q][j]] for j in [4, 5, 6, h])


def tri(a):
    # Fourth point is the moving anchor
    for move, f in triangle(dict(enumerate(a))):
        yield move[(0, 3)], move[(1, 3)], Q(f.numerator, f.denominator)


def product_terms():
    for t, c in terms():
        n = tuple(sum(t[k] > 0 for k in K[q] if k >= 0) for q in [0, 2])
        if n == (4, 4):
            continue
        if n[0] == 3:
            for u, r in expand(t, 0, all_nodes):
                a = joined(u, 2, 3)
                g = u[K[2][1]]
                y = joined(u, 1, 3)
                if min(a) > 0:
                    for inc, shift, m in raise4(a, -g):
                        z = tuple(k - j for k, j in zip(y, inc))
                        l = joined(u, 3, 1)[:2]
                        if min(z) > 0:
                            yield (8,) + z, (8 - g,) + shift, l, c * r * m
                        else:
                            for x, b, d in tri(z):
                                yield (), (8 - g,) + shift, (
                                    l[0] + x,
                                    l[1] + b,
                                ), c * r * m * d
                else:
                    for w, z in expand(u, 2, list(range(1, 7))):
                        k = joined(w, 1, 3)
                        yield (), (8,) + k, joined(w, 3, 1)[:2], c * r * z
        else:
            assert t[1] == 0
            for u, r in expand(t, 2, all_nodes):
                k = joined(u, 3, 1)
                f = joined(u, 0, 1)
                yield (8,) + f, (8,) + k, joined(u, 1, 3)[:2], c * r


def zero_terms():
    for s in gzip.open("path0.raw.gz", "rt"):
        a, b, h, u, v, x, y, k, i, j, r = map(int, s.split()[0].split(","))
        f = Q(s.split()[1])
        H = [a, b, 16 - h - a - b]
        F = (u, v, 16 - h - u - v, h)
        assert min(F) == 0
        for move, w in triangle(dict(enumerate(F))):
            z = [H[i] + move[(i, 3)] for i in range(3)]
            assert sum(z) == 16 and min(z) > 0
            for _, m in triangle(dict(enumerate(z + [0]))):
                yield (), (8 + r, x, y, 16 + 2 * r - x - y - k, k), (i, j), f * Q(
                    w.numerator * m.numerator, w.denominator * m.denominator
                )


@lru_cache(maxsize=1024)
def factors(k):
    if not k:
        return star.ctx.constant(1), 0, 0, 0
    q, u, v, z, w = k
    assert min(u, v, z, w) > 0 and max(u, v, z, w) < q and sum(k) == 3 * q
    return star.star(q, u, v, w)


def plane():
    tabs = defaultdict(Counter)
    counts = Counter()
    for L, R, (x, y), c in chain(product_terms(), zero_terms()):
        tabs[L][R, x, y] += c
        counts[len(L), R[0]] += 1
    report("collected", len(tabs), sum(len(b) for b in tabs.values()), counts)
    total = star.ctx.constant(0)
    terms = 0
    for i, (k, row) in enumerate(sorted(tabs.items())):
        p, u, v, d = factors(k)
        inner = star.ctx.constant(0)
        for (R, x, y), c in row.items():
            if not c:
                continue
            b, g, j, e = factors(R)
            U = u + g + x
            V = v + j + y
            W = d + e
            assert U <= 7 and V <= 7 and W <= 18, (k, R, U, V, W)
            inner += c * b * ep.A ** (7 - U) * ep.B ** (7 - V) * ep.D ** (18 - W)
            terms += 1
        if inner:
            total += p * inner
        if i % 100 == 0:
            report("progress", i, terms, len(total))
    poly = total.compose(sy.A, sy.E, sy.U, sy.V, sy.T)
    rows = list(sy.m.rows(sy.restore(poly) * Q(-1, factorial(14)), (7, 7, 24)))
    with gzip.open("products.tmp", "wt", compresslevel=2) as f:
        json.dump(
            [
                dict(
                    tags=len(tabs),
                    terms=terms,
                    classes=sorted([*j, x] for j, x in counts.items()),
                ),
                rows,
            ],
            f,
            separators=(",", ":"),
        )
    Path("products.tmp").replace("products.plane.gz")
    report("solved", len(rows), sha256(json.dumps(rows).encode()).hexdigest())


if __name__ == "__main__":
    counts = prepare()
    Path("bridges.json").write_text(json.dumps(counts, indent=1) + "\n")
    plane()
