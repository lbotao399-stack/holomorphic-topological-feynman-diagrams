"""Two heavy faces of the cube. Transport the full original density to paths and products."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import factorial as fac, prod
import gzip, json
from pathlib import Path
import networkx as nx
import path_bare
from routes import trees

E = (
    (0, 1),
    (0, 2),
    (0, 3),
    (1, 4),
    (1, 5),
    (2, 6),
    (2, 4),
    (3, 6),
    (3, 5),
    (4, 7),
    (5, 7),
    (6, 7),
)
D = (
    (2, 0),
    (0, 1),
    (1, 2),
    (3, 0),
    (2, 3),
    (4, 1),
    (0, 4),
    (1, 5),
    (5, 2),
    (3, 4),
    (5, 3),
    (4, 5),
)
pairs = tuple(combinations(range(4), 2))
gamma = [0] + [fac(k) for k in range(25)]
q = 8


@cache
def splits(n, d):
    if d == 1:
        return [(n,)]
    return [(j, *w) for j in range(n + 1) for w in splits(n - j, d - 1)]


@cache
def raise4(base, r):
    Q = q + r
    out = []
    for v in splits(r, 4):
        c = tuple(a + b for a, b in zip(base, v))
        assert sum(c) == 2 * Q and min(c) > 0 and max(c) < Q
        mult = (
            fac(r)
            * prod(gamma[a] // gamma[b] for a, b in zip(c, base))
            // prod(map(fac, v))
        )
        out.append((v, c, mult))
    return out


@cache
def charge(s, a, b):
    if s == 4:
        return len(splits(a, 4))
    assert s == 3
    return sum(
        len(splits(a - k, 3)) * len(splits(b - k, 3)) for k in range(min(a, b) + 1)
    )


def edge(u, v):
    return (u, v) if u < v else (v, u)


def triangle(arms):
    # Return coefficients and anchor-pair powers including every numerator.
    positive = [v for v, a in arms.items() if a > 0]
    negative = [v for v, a in arms.items() if a <= 0]
    assert (
        sum(arms.values()) == 2 * q and len(positive) == 3 and len(negative) in (1, 2)
    )
    i = negative[0]
    j = negative[1] if len(negative) == 2 else None
    r = -arms[i]
    s = -arms[j] if j is not None else 0
    for k in range(min(r, s) + 1):
        Q = q + r + s - k
        for m in splits(r - k, 3):
            for n in splits(s - k, 3):
                signed = Counter()
                weight = F((-1) ** k * fac(r) * fac(s), fac(k) * prod(map(fac, m + n)))
                if k:
                    signed[edge(i, j)] -= k
                for l, v in enumerate(positive):
                    a = arms[v] + m[l] + n[l]
                    assert 0 < a < Q
                    weight *= F(gamma[Q - a], gamma[arms[v]])
                    signed[edge(positive[l - 1], positive[l - 2])] += Q - a
                    signed[edge(i, v)] -= m[l]
                    if n[l]:
                        signed[edge(j, v)] -= n[l]
                yield signed, weight


def plan(w, H):
    F0 = 9 - H
    B = 10 - 2 * H
    anchors = (10 - 2 * F0, 1, 3, F0)
    p = {(j, k): 0 for j, k in combinations(range(6), 2)}
    for e, t in zip(D, w):
        p[edge(*e)] = t
    a = tuple(16 - sum(t for e, t in p.items() if j in e) for j in anchors + (B,))
    c = tuple(p[edge(H, j)] for j in anchors)
    r = sum(c) - 16
    assert r >= 0 and a[3] <= 0
    cost = 0
    for v in splits(r, 4):
        b = tuple(x - y for x, y in zip(a, v + (0,)))
        neg = [-k for k in b if k <= 0]
        assert len(neg) in (1, 2)
        cost += charge(5 - len(neg), neg[0], neg[-1])
    return cost, p, anchors, B, a, c, r


def collect(polynomial, archive, counts):
    path = Counter()
    products = Counter()
    scale = 21600 * gamma[8]
    minimum = 8
    for w, c0 in polynomial:
        W = c0 * prod(gamma[u] for u in w) * 21600
        assert W.denominator == 1
        chosen = min((plan(w, H) for H in (4, 5)), key=lambda a: a[0])
        cost, p, anchors, B, a, c, r = chosen
        counts["chosen", 9 - anchors[3]] += 1
        counts["first", r] += 1
        t = [p[edge(B, j)] for j in anchors]
        d = [p[edge(anchors[3], j)] for j in anchors[:3]]
        for v, H, M in raise4(c, r):
            u = tuple(x - y for x, y in zip(a, v + (0,)))
            assert sum(u) == 16 and u[3] <= 0
            weight = int(W) * M
            counts["middle", sum(x > 0 for x in u)] += 1
            if min(u[:3] + u[4:]) > 0:
                s = -u[3]
                for j, A, N in raise4(u[:3] + u[4:], s):
                    g = t[3] - j[3]
                    left = [d[i] - j[i] for i in range(3)]
                    assert sum(left) + g + H[3] == 16 and sum(t[:3]) + g + A[3] == 16
                    cols = []
                    for k in range(3):
                        l = left[k] + max(0, H[3] + H[k] - q - r)
                        b = t[k] + max(0, A[3] + A[k] - q - s)
                        minimum = min(minimum, q - l, q - b, 2 * q - l - b - g)
                        cols.append((H[k], left[k], A[k], t[k]))
                    key = (g, r, H[3], s, A[3], *sorted(cols))
                    flip = (
                        g,
                        s,
                        A[3],
                        r,
                        H[3],
                        *sorted((c, d, a, b) for a, b, c, d in cols),
                    )
                    order = min(key, flip)
                    path[
                        bytes(
                            x + 32
                            for x in (
                                *order[:5],
                                *(v for col in order[5:] for v in col),
                            )
                        )
                    ] += (
                        weight * N
                    )
                    counts["path", g] += 1
            else:
                ext = Counter(
                    {
                        edge(i, j): p[edge(i, j)]
                        for i, j in combinations(anchors + (B,), 2)
                    }
                )
                for move, k in triangle(dict(zip(anchors + (B,), u))):
                    counts["bubble", 0] += 1
                    after = ext.copy()
                    after.update(move)
                    blinks = {j: after[edge(B, j)] for j in anchors}
                    assert sum(blinks.values()) == 16
                    if min(blinks.values()) > 0:
                        assert max(blinks.values()) < q
                        choices = [(Counter(), tuple(blinks.values()), 1)]
                    else:
                        choices = ((extra, (), f) for extra, f in triangle(blinks))
                    for extra, b, f in choices:
                        powers = tuple(
                            after[edge(i, j)] + extra[edge(i, j)]
                            for i, j in combinations(anchors, 2)
                        )
                        for l in range(4):
                            assert (
                                H[l]
                                + (b[l] if b else 0)
                                + sum(y for e, y in zip(pairs, powers) if l in e)
                                == 16
                            )
                        products[(H, b, powers)] += weight * k * f
                        counts["product", int(bool(b))] += 1
    assert minimum > 0

    def encode(values):
        digest = sha256()
        n = 0
        for k in sorted(values):
            v = values[k]
            if v:
                line = (
                    str(
                        (
                            tuple(x - 32 for x in k) if isinstance(k, bytes) else k,
                            str(v),
                        )
                    )
                    + "\n"
                )
                digest.update(line.encode())
                n += 1
                if archive is not None:
                    archive.write(line.encode())
        return dict(rows=n, sha256=digest.hexdigest())

    return dict(
        paths=encode(path),
        products=encode(products),
        denominator=scale,
        minimum=minimum,
    )


def main():
    parser = ArgumentParser()
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    obj, poly, raw = path_bare.stream(298)
    assert tuple(tuple(sorted(e)) for e in obj._core) == E
    assert nx.is_isomorphic(nx.Graph(D), nx.octahedral_graph())
    assert {frozenset(range(12)) - t for t in trees(E)} == trees(D)
    cuts = []
    for n in range(2, 6):
        for S in combinations(range(6), n):
            slots = [k for k, (i, j) in enumerate(D) if i in S and j in S]
            if slots:
                cuts.append((q * (n - 1), slots))
    strict = q

    def rows():
        nonlocal strict
        for j in range(len(poly)):
            w = tuple(1 + int(x) for x in poly.monomial(j))
            assert sum(w) == 40 and 0 < min(w) <= max(w) < 8
            strict = min(
                strict, min(bound - sum(w[i] for i in slots) for bound, slots in cuts)
            )
            assert strict > 0
            yield w, F(str(poly.coefficient(j)))

    counts = Counter()
    if args.archive:
        with gzip.open(args.archive, "wb", compresslevel=2) as out:
            stats = collect(rows(), out, counts)
    else:
        stats = collect(rows(), None, counts)
    print(
        json.dumps(
            dict(
                index=298,
                source=raw,
                scalar_margin=strict,
                chains=len(poly),
                edges=E,
                dual=D,
                trees=len(trees(E)),
                counts=sorted([a, b, c] for (a, b), c in counts.items()),
                **stats
            ),
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
