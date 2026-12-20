"""Fusion, rotation exponents and stack exchange for integral M2 ground sectors.

Run python3 -IB fusion.py with python-flint installed. The two calculations
use weight multiplicities and exact Weyl determinants in a cyclotomic ring.
"""

import sys
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import accumulate, combinations, pairwise, permutations, product
from pathlib import Path

from flint import fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parent))
import segments


def sheets(r):
    return tuple(y - x for x, y in pairwise((0,) + r + (0,)))


def partial(v):
    assert not sum(v)
    return tuple(accumulate(v))[:-1]


def shifted(v):
    return tuple(x + len(v) - i - 1 for i, x in enumerate(v))


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def labels(N, M):
    out = {}
    for cycle in segments.zhu.necklaces(N, M):
        B, R = segments.zhu.path(N, M, [cycle])
        r = segments.segments(N, M, B)[1:-1]
        s = segments.segments(M, N, [x * Q(N, M) for x in R])[1:-1]
        assert r not in out
        out[r] = s
        # Compare the torus points from the actual polynomial roots and charges.
        x = {(N * b - N * (N - 1) // 2) % (N + M) for b in B}
        y = {(N * v - M * (M - 1) // 2) % (N + M) for v in R}
        assert x == set(exponents(N, M, r)) and y == set(exponents(M, N, s))
        shift = N + N * (N - 1) // 2 - M * (M - 1) // 2
        assert y == {(i + shift) % (N + M) for i in set(range(N + M)) - x}
    return dict(sorted(out.items()))


def exponents(N, M, r):
    return tuple((N * v - N * (N - 1) // 2) % (N + M) for v in shifted(sheets(r)))


@lru_cache(None)
def weights(v):
    # Successive restriction of the GL(N) character to GL(N-1).
    if len(v) == 1:
        return {v: 1}
    out = Counter()
    for row in product(*(range(y, x + 1) for x, y in pairwise(v))):
        last = sum(v) - sum(row)
        for w, a in weights(row).items():
            out[w + (last,)] += a
    return out


def parity(permutation):
    return (-1) ** sum(x > y for x, y in combinations(permutation, 2))


def fold(v, q):
    N = len(v)
    r = [x % q for x in v]
    order = sorted(r)
    if len(set(order)) < N:
        return None, 0
    assert sum(v) == N * (N - 1) // 2
    cycles, rem = divmod(sum(v) - sum(r), q)
    assert rem == 0
    k, s = divmod(cycles, N)
    final = [x + q * (k + (j < s)) for j, x in enumerate(order)]
    final.sort(reverse=True)
    assert final[0] - final[-1] < q
    pos = {x % q: i for i, x in enumerate(final)}
    return partial(tuple(x - N + i + 1 for i, x in enumerate(final))), parity(
        [pos[x] for x in r]
    )


def fuse(N, M, r, s):
    base = shifted(sheets(s))
    out = Counter()
    for w, mult in weights(sheets(r)).items():
        dst, sign = fold(tuple(x + y for x, y in zip(base, w)), N + M)
        if sign:
            out[dst] += sign * mult
    assert min(out.values()) >= 0
    return +out


def adjoint(M, r):
    # Add a sheet unit and remove a sheet unit, keeping both steps regular.
    v = list(sheets(r))
    out = Counter()

    def allowed():
        return v[0] - v[-1] <= M and all(x >= y for x, y in pairwise(v))

    for i in range(len(v)):
        v[i] += 1
        if allowed():
            for j in range(len(v)):
                v[j] -= 1
                if allowed():
                    out[partial(v)] += 1
                v[j] += 1
        v[i] -= 1
    gaps = [x - y for x, y in pairwise(v)] + [M - v[0] + v[-1]]
    out[r] -= 1
    assert out[r] == sum(x > 0 for x in gaps) - 1
    assert all(k == r or h == 1 for k, h in out.items())
    return +out


def h(M, r):
    return segments.sector(M, (0,) + r + (0,))[1]


def phase(N, M, r, s, u):
    d = tuple(x + y - z for x, y, z in zip(r, s, u))
    assert min(d) >= 0
    v, w, p = map(sheets, (r, s, d))
    power = Q(N, N + M) * (dot(v, w) - dot(v, p) - dot(w, p) + Q(dot(p, p), 2) - sum(d))
    delta = h(M, u) - h(M, r) - h(M, s)
    assert delta == power + sum(d)
    return d, delta


def alternants(N, M, table):
    q = N + M
    modulus = fmpz_poly.cyclotomic(q)
    vacuum = (0,) * (N - 1)
    for r in table:
        x = exponents(N, M, r)
        terms = [(y, parity(y)) for y in permutations(x)]
        out = {}
        for s in table:
            v = shifted(sheets(s))
            a = [0] * q
            for y, sign in terms:
                a[dot(v, y) % q] += sign
            out[s] = fmpz_poly(a) % modulus
        assert out[vacuum]
        for s, row in table.items():
            for u, rule in row.items():
                rhs = sum((m * out[p] for p, m in rule.items()), fmpz_poly([]))
                assert not (out[s] * out[u] - out[vacuum] * rhs) % modulus


def replay(N, M):
    swap = labels(N, M)
    assert {v: k for k, v in swap.items()} == labels(M, N)
    table = {r: {s: fuse(N, M, r, s) for s in swap} for r in swap}
    other = {r: {s: fuse(M, N, r, s) for s in swap.values()} for r in swap.values()}
    theta = (1,) * (N - 1)
    assert swap[theta] == (1,) * (M - 1)
    channels = multiplicity = 0
    for r, row in table.items():
        assert row[theta] == adjoint(M, r)
        assert h(M, r) == h(N, swap[r])
        for s, rule in row.items():
            assert rule == table[s][r]
            assert set(rule) <= swap.keys()
            assert {swap[u]: a for u, a in rule.items()} == other[swap[r]][swap[s]]
            leading = tuple(i + j for i, j in zip(r, s))
            assert rule[leading] == int(leading in swap)
            for u, a in sorted(rule.items()):
                d, delta = phase(N, M, r, s, u)
                _, partner = phase(M, N, swap[r], swap[s], swap[u])
                assert delta == partner
                channels += 1
                multiplicity += a
                if (N, M) == (3, 4) and r == s == theta:
                    print(
                        "out",
                        u,
                        "copies",
                        a,
                        "screenings",
                        d,
                        "power",
                        delta,
                        "swapped",
                        swap[u],
                    )
    alternants(N, M, table)
    alternants(M, N, other)
    print(
        "ranks",
        N,
        M,
        "sectors",
        len(table),
        "ordered pairs",
        len(table) ** 2,
        "outputs",
        channels,
        "with multiplicity",
        multiplicity,
        "determinant identities",
        2 * len(table) ** 3,
    )
    weights.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n, m in [(2, 3), (2, 5), (3, 4), (3, 5), (3, 7), (4, 5), (5, 6)]:
        replay(n, m)
