"""Exact tests of after-integration Wilson shifts. Run from any directory."""

from itertools import product
from math import comb, lcm
from fractions import Fraction as F
from collections import Counter

import json

from flint import nmod_mat, fmpq_mat
from jets import Piece, pairs, shapes, HERE


def sign_certificate(Q, u, v):
    # Four times each Bernstein coefficient, with the resistance monomials kept.
    plus = minus = 0
    for a, b in product(range(u + 1), range(v + 1)):
        f = sum(
            x * comb(a, i) * comb(b, j) * (2 // comb(u, i)) * (2 // comb(v, j))
            for (d, i, j), x in Q.items()
            if d == u and i <= a and j <= b
        )
        if f:
            plus += max(f.coeffs()) > 0
            minus += min(f.coeffs()) < 0
    return "?" if plus and minus else "+" if plus else "-" if minus else "0"


def combine(row):
    active = set(row) - {"0"}
    return "0" if not active else next(iter(active)) if len(active) == 1 else "?"


def rx(g, u, root):
    """Fix the prescribed ground currents, solve on bulk vertices, integerize."""
    l = g.l
    edges = g.edges[l:]
    assert all(i >= l and j >= l for i, j in edges)
    assert sum(u) == 1 and min(u) > 0
    n = g.v - 1
    L = [[0] * n for i in range(n)]
    for i, j in edges:
        for p, a in ((i, 1), (j, -1)):
            for q, b in ((i, 1), (j, -1)):
                if p < l + n and q < l + n:
                    L[p - l][q - l] += a * b
    rhs = [F(i == root) for i in range(n + 1)]
    for i, (x, y) in enumerate(g.edges[:l]):
        assert x == i
        rhs[y - l] -= u[i]
    assert sum(rhs) == 0
    sol = fmpq_mat(L).solve(fmpq_mat([[str(z)] for z in rhs[:-1]]))
    V = [F(str(sol[i, 0])) for i in range(n)] + [F(0)]
    c = 1 - min(V)
    r = [(V[y - l] + c) / u[i] for i, (x, y) in enumerate(g.edges[:l])] + [F(1)] * len(
        edges
    )
    d = lcm(*(t.denominator for t in r))
    return [int(s * d) for s in r]


def sample(w, u, root, channel=None):
    g = w.g
    r = rx(g, u, root)
    a = [0] * len(w.a)
    for i, v in zip(w.ix, r):
        a[i] += v
    point = []
    for k in w.deleted:
        i = w.ix[k]
        t = F(r[k], a[i])
        point.append(t if w.edges[i][0] in g.edges[k] else 1 - t)
    s, t = point

    def ev(data):
        out = [F(0)] * 3
        for (d, i, j), f in data.items():
            out[d] += int(f(*a)) * s**i * t**j
        return out

    Y = int(w.Y.d(*a))
    currents = [[c / -Y for c in ev(row)[:2]] for row in w.spokes]
    assert [row[int(root == g.xroot)] for row in currents] == u
    assert all(sum(col) == 1 and min(col) > 0 for col in zip(*currents))
    if channel is None:
        return
    return currents, ev(channel)


def monomials(l, d):
    if l == 0:
        yield ()
    else:
        for i in range(d + 1):
            for row in monomials(l - 1, d - i):
                yield (i,) + row


def rank_tests(w, Q, l):
    """Test the jet recurrence on finite sums of actual positive chart points."""
    modulus = 1000000007

    def red(q):
        return q.numerator * pow(q.denominator, -1, modulus) % modulus

    rng = 17
    grid = []
    for _ in range(80):
        vals = []
        for i in range(l):
            rng = rng * 16807 % 2147483647
            vals.append(rng % 41 + 1)
        u = [F(z, sum(vals)) for z in vals]
        rows, coef = sample(w, u, w.g.yroot, Q)
        assert coef[0]
        grid.append(([[red(t) for t in row] for row in rows], list(map(red, coef))))

    out = []
    for stride, d, h in ((1, 4, 1), (1, 4, 2), (1, 4, 3), (2, 2, 2), (2, 4, 1)):
        assert h <= 3
        D = stride ** (l - 1)
        r = d + (h - 1) * D
        rows = list(monomials(l, r))
        cols = list(monomials(l, d))
        T = {}
        for exp in monomials(l, r + d):
            v = 0
            for weights, q in grid:
                b0, b1, b2 = q
                for j, (u, w1) in zip(exp, weights):
                    if j == 0:
                        continue
                    m = j * stride
                    a = pow(u, m, modulus)
                    b = m * w1 * pow(u, m - 1, modulus) % modulus
                    c = (
                        comb(m, 2) * w1**2 * pow(u, m - 2, modulus) % modulus
                        if m >= 2
                        else 0
                    )
                    b0, b1, b2 = (
                        (b0 * a) % modulus,
                        (b1 * a + b0 * b) % modulus,
                        (b2 * a + b1 * b + b0 * c) % modulus,
                    )
                v += (b0, b1, b2)[h - 1]
            T[exp] = v % modulus
        rank = nmod_mat(
            [
                [T[tuple(a + b for a, b in zip(row, col))] for col in cols]
                for row in rows
            ],
            modulus,
        ).rank()
        assert rank == len(cols) - (comb(d - h * D + l, l) if d >= h * D else 0), (
            stride,
            h,
            d,
            l,
            rank,
        )
        out.append([stride, h, d, len(rows), len(cols), rank])
    return out


def replay():
    table = json.loads((HERE / "jets.json").read_text())
    keys = {(i, tuple(pair)): k for i, order, pair, k, cert in table["rows"]}
    records = []
    ranks = {}
    count = 0
    for index, g, order in shapes():
        w = Piece(g)
        vals = [i * i + 1 for i in range(g.l)]
        u = [F(x, sum(vals)) for x in vals]
        for root in (g.xroot, g.yroot):
            sample(w, u, root)
            count += 1
        for src in (0, 1):
            assert sum(row[src, 0, 0] for row in w.spokes) == -w.Y.d
            assert not sum(row[src, src, 1 - src] for row in w.spokes)
            assert all(sign_certificate(row, src, 1 - src) == "-" for row in w.spokes)
        for pair in pairs(g):
            H, Q = w.base(pair)
            k = keys[index, pair]
            Y = w.Y.d ** (1 + int(k <= 2))
            q = {z: f / Y for z, f in Q.items()}
            codes = "".join(sign_certificate(q, a, 2 - a) for a in range(3))
            records.append([index, "".join(map(str, pair)), k, -g.flag, codes])
            if (index, pair) in ((120, (1, 2)), (444, ())):
                ranks[index] = rank_tests(w, Q, g.l)
    counts = []
    for i, j, n in (
        (0, 0, 42),
        (1, 1, 23),
        (2, 2, 42),
        (0, 1, 21),
        (1, 2, 21),
        (0, 2, 19),
    ):
        t = Counter(combine(x[-1][i : j + 1]) for x in records)
        assert t["+"] + t["-"] == n
        counts.append([i, j, dict(sorted(t.items()))])
    for k in (0, 2):
        assert (
            sum(
                next((t for t in (x[-1][:: 1 if k == 0 else -1]) if t != "0"), "?")
                in "+-"
                for x in records
            )
            == 45
        )
    return dict(support_checks=count, counts=counts, finite_ranks=ranks, rows=records)


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
