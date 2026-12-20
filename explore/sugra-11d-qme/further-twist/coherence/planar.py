"""Relative planar Hamiltonian chains and a single-profile Metoki representative."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, perm

P = 1009

# Unnormalised iterated transvectants, alternating separately on the three pairs.
TERMS = (
    (1, 1, 1, 0, 6, 6, -163368),
    (1, 1, 1, 1, 5, 6, 71786),
    (1, 1, 1, 2, 4, 6, -1307358),
    (1, 1, 1, 3, 3, 6, -2726009),
    (1, 1, 3, 0, 4, 6, -2064920),
    (1, 1, 3, 1, 3, 6, 12104235),
    (1, 1, 3, 3, 1, 6, -118210950),
    (1, 1, 3, 4, 0, 6, -2692661400),
    (1, 3, 1, 2, 6, 2, 5594160),
    (1, 3, 1, 3, 5, 2, -17554680),
    (1, 3, 3, 0, 6, 2, 1573000),
    (1, 3, 3, 1, 5, 2, -121042350),
    (3, 1, 1, 0, 4, 6, 20900880),
    (3, 1, 5, 0, 0, 6, 2854051200),
    (3, 3, 1, 0, 6, 2, -290690400),
)


@cache
def pair(s, t, k):
    # (h,i) means p^(h-i) q^i. The result also includes a scalar multiplier.
    h, i = s
    d, j = t
    c = sum(
        (-1) ** u
        * comb(k, u)
        * perm(h - i, k - u)
        * perm(i, u)
        * perm(d - j, u)
        * perm(j, k - u)
        for u in range(k + 1)
    )
    return (h + d - 2 * k, i + j - k), c


@cache
def metoki(w):
    if tuple(h for h, _ in w) != (1, 1, 3, 3, 4, 4, 5, 5, 6):
        return 0
    assert w[:2] == ((1, 0), (1, 1))
    total = 0
    for i, j, k, h, m, n, c in TERMS:
        cubics, x = pair(w[2], w[3], i)
        quartics, y = pair(w[4], w[5], j)
        quintics, z = pair(w[6], w[7], k)
        if not x * y * z:
            continue
        a, r = pair(cubics, quintics, h)
        if not r:
            continue
        b, s = pair(a, w[8], m)
        if not s:
            continue
        scalar, t = pair(b, quartics, n)
        assert not t or scalar == (0, 0)
        total += c * x * y * z * r * s * t
    return total


def words(total, minimum):
    # Two possible translations, then positive costs in ascending order.
    gens = [(h, j) for h in range(1, total + 5) if h != 2 for j in range(h + 1)]

    def visit(left, start, w, charge):
        if left == 0 and charge in (0, 2) and len(w) >= minimum:
            yield charge, w
        for u in range(start, len(gens)):
            h, j = gens[u]
            if h - 2 > left or (h >= 3 and left < (minimum - len(w)) * (h - 2)):
                break
            yield from visit(left - h + 2, u + 1, w + (gens[u],), charge + h - 2 * j)

    yield from visit(total, 0, (), 0)


def lower(w):
    for u, (h, j) in enumerate(w):
        z = (h, j + 1)
        if j < h and (u + 1 == len(w) or w[u + 1] != z):
            yield w[:u] + (z,) + w[u + 1 :], h - j


def boundary(w):
    for i, j in combinations(range(len(w)), 2):
        (h, a), (k, b) = w[i], w[j]
        c = h * b - k * a
        if not c or h + k in (2, 4):  # zero field or linear field
            continue
        t = h + k - 2, a + b - 1
        v = w[:i] + w[i + 1 : j] + w[j + 1 :]
        if t in v:
            continue
        u = sum(z < t for z in v)
        yield v[:u] + (t,) + v[u:], (-1) ** (i + j + u) * c


class Echelon:
    def __init__(self):
        self.rows = {}

    def reduce(self, vec, stop=False):
        x = dict(vec)
        out = {}
        while x:
            t = min(x)
            c = x.pop(t) % P
            if not c:
                continue
            if t in self.rows:
                for u, k in self.rows[t].items():
                    x[u] = x.get(u, 0) - c * k
            elif stop:
                inv = pow(c, -1, P)
                self.rows[t] = {u: v * inv % P for u, v in x.items() if v % P}
                return True
            else:
                out[t] = c
        return False if stop else out

    def add(self, vec):
        return self.reduce(vec, True)


def compute(total, minimum=1):
    terms = defaultdict(lambda: [[], []])
    for charge, w in words(total, minimum):
        terms[len(w)][charge // 2].append(w)
    lower_rank = {}
    dims = {}
    prev = None
    prev_ids = {}
    previous_map = {}
    print("weight", total, "degree, dimensions at 0 and 2, quotient, chain rank")
    for n in range(minimum, max(terms) + 1):
        zero, two = terms[n]
        ids = {w: i for i, w in enumerate(zero)}
        red = Echelon()
        for w in two:
            assert red.add({ids[v]: c for v, c in lower(w)})
        basis = [i for i in range(len(zero)) if i not in red.rows]
        assert len(basis) == len(zero) - len(two)
        dims[n] = len(basis)
        d = {}
        rank = Echelon()
        for i in basis:
            x = {}
            if prev is not None:
                fused = Counter()
                for t, c in boundary(zero[i]):
                    fused[prev_ids[t]] += c
                x = prev.reduce(fused)
                comp = Counter()
                for t, c in x.items():
                    for z, v in previous_map[t].items():
                        comp[z] += c * v
                assert all(c % P == 0 for c in comp.values())
            d[i] = x
            rank.add(x)
        lower_rank[n] = len(rank.rows)
        print(n, len(zero), len(two), len(basis), lower_rank[n] if n > minimum else "-")
        if (total, n) == (14, 9):
            witness(zero, two, terms[10][0], d)
        prev, prev_ids, previous_map = red, ids, d
    residual = {
        n: h - lower_rank[n] - lower_rank.get(n + 1, 0)
        for n, h in dims.items()
        if n > minimum
    }
    if minimum == 1:
        assert not dims[1]
    possible = {n: d for n, d in residual.items() if d}
    assert possible == ({9: 1} if total == 14 else {})
    print("remaining dimensions", possible)


def witness(zero, two, ten, d):
    for w in two:
        assert sum(c * metoki(t) for t, c in lower(w)) == 0
    for w in ten:
        assert sum(c * metoki(t) for t, c in boundary(w)) == 0
    values = {w: metoki(w) for w in zero if metoki(w)}
    print(
        "integer invariant tests",
        len(two),
        "closure tests",
        len(ten),
        "nonzero",
        len(values),
    )
    print("first term", *next(iter(values.items())))
    # Add the cochain to the row span of the degree-nine boundary.
    rows = defaultdict(dict)
    for w, col in d.items():
        for v, c in col.items():
            rows[v][w] = c
    ann = Echelon()
    for row in rows.values():
        ann.add(row)
    before = len(ann.rows)
    assert before == 87 and ann.add({w: metoki(zero[w]) for w in d})
    print("with the cocycle", before, "to", len(ann.rows), "mod", P)


if __name__ == "__main__":
    compute(10)
    compute(14)
    compute(18, 12)
