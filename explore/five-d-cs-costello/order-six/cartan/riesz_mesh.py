"""Exact dyadic Riesz elimination and a determinant lower bound on one grounded monomial."""

from fractions import Fraction as F
from itertools import combinations
from math import prod
import json
from flint import arb, ctx, fmpq

q = F(15, 2)
edges = [
    (0, 1),
    (0, 2),
    (0, 3),
    (0, 4),
    (1, 3),
    (1, 5),
    (2, 4),
    (2, 5),
    (3, 4),
    (3, 5),
    (4, 5),
] + [(j, 6) for j in reversed(range(6))]
pilot = [106, 59, 121, 37, 47, 6, 248, 6, 316, 13, 6, 20, 166, 160, 121, 76, 128]


def ball(x):
    return arb(fmpq(x.numerator, x.denominator))


def gamma(x):
    assert x > 0
    return ball(x).gamma()


def edge(i, j):
    return tuple(sorted((i, j)))


def tree(vertices, c):
    # Elimination of a rational Laplacian minor.
    c = c.copy()
    det = F(1)
    for v in vertices[:-1]:
        C = sum(a for e, a in c.items() if v in e)
        assert C > 0
        det *= C
        I = [i for i in vertices if edge(v, i) in c]
        for i, j in combinations(I, 2):
            e = edge(i, j)
            c[e] = c.get(e, 0) + c[edge(v, i)] * c[edge(v, j)] / C
        for i in I:
            del c[edge(v, i)]
    return det


def resistance(vertices, c):
    # Coefficient of the new edge in the tree polynomial.
    U = tree(vertices, c)
    return {
        e: tree(vertices, {**c, e: c.get(e, 0) + 1}) / U - 1
        for e in combinations(vertices, 2)
    }


def split(a, total, bits):
    # Normalize, then distribute the remaining quanta by largest remainders.
    steps = total * 2**bits
    assert steps.denominator == 1
    raw = {e: t * steps / sum(a.values()) for e, t in a.items()}
    out = {e: int(t) for e, t in raw.items()}
    left = int(steps) - sum(out.values())
    assert 0 <= left < len(a)
    for e in sorted(out, key=lambda e: out[e] - raw[e])[:left]:
        out[e] += 1
    assert min(out.values()) > 0
    return {e: F(n, 2**bits) for e, n in out.items()}


def calculate():
    ctx.prec = 160
    vertices = list(range(7))
    c = dict(zip(edges, map(F, pilot), strict=True))
    key = 643369123451019
    a = {e: F(1 + ((key >> (3 * i)) & 7)) for i, e in enumerate(edges)}
    h = len(vertices) - 1
    assert sum(a.values()) == q * h
    U = tree(vertices, c)
    R = resistance(vertices, c)
    normal = prod(gamma(t) for t in a.values())
    rising = prod(q * h + i for i in range(h))
    lower = (
        normal
        / gamma(q * h)
        * ball(prod((c[e] / t) ** int(t) for e, t in a.items()))
        * ball(rising / U) ** ball(q)
    )
    upper = normal / gamma(q)
    steps = []
    for _ in range(h - 1):
        S, v = min((sum(t for e, t in a.items() if i in e), i) for i in vertices)
        T = S - q
        assert 0 < T < q and set(a) == set(c)
        vertices.remove(v)
        I = [i for i in vertices if edge(i, v) in a]
        f = {i: c.pop(edge(i, v)) for i in I}
        star = {i: a.pop(edge(i, v)) for i in I}
        C = sum(f.values())
        pair = {(i, j): f[i] * f[j] / C for i, j in combinations(I, 2)}
        proposal = {e: q * t * R[e] for e, t in pair.items()}
        for i in I:
            assert q * f[i] * R[edge(i, v)] - sum(
                t for e, t in proposal.items() if i in e
            ) == f[i] / C * (2 * q - sum(q * f[j] * R[edge(j, v)] for j in I))
        beta = split(proposal, T, 24)
        for e, t in pair.items():
            c[e] = c.get(e, 0) + t
            a[e] = a.get(e, 0) + beta[e]
        assert all(R[e] == r for e, r in resistance(vertices, c).items())
        left = {i: star[i] - sum(t for e, t in beta.items() if i in e) for i in I}
        assert min(left.values()) > 0 and sum(left.values()) == q - T
        upper *= gamma(T) / gamma(q - T)
        upper *= prod(gamma(left[i]) / gamma(star[i]) for i in I)
        upper *= prod(ball(t / T) ** ball(t) for t in beta.values())
        steps.append(
            dict(
                vertex=v,
                excess=str(T),
                neighbors=I,
                quanta=[int(t * 2**24) for t in beta.values()],
                minimum_slack=str(min(left.values())),
            )
        )
    assert list(a.values()) == [q] and upper > lower > 0
    scale = 10**42
    lo = int((lower * scale).floor().unique_fmpz())
    hi = int((upper * scale).ceil().unique_fmpz())
    assert 0 < lo < hi
    return dict(key=key, tree=int(U), steps=steps, scale=scale, lower=lo, upper=hi)


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2))
