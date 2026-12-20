"""Wick and kernel verification with two marks sharing the output vertex.

Use arbitrary field parities and nonclosed inputs. Each signed channel
is computed before comparing its coefficient to that of the graph identity.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random

import sympy as sp

from verify_marked import Graph, bv, face_value, normalize, polygon, theta, wick


def two_marks(g, rng):
    root = g.nv - 1
    adj = [i + j - root for i, j in g.edges if root in (i, j)]
    a, b = rng.sample(adj, 2)
    perm = [v for v in range(root) if v not in (a, b)]
    rng.shuffle(perm)
    perm.extend([a, b, root])
    edges = []
    for u, v in g.edges:
        if root in (u, v):
            u, v = u + v - root, root
        elif rng.randrange(2):
            u, v = v, u
        edges.append((perm.index(u), perm.index(v)))
    rng.shuffle(edges)
    return Graph(g.nv, edges), [edges.index((i, root)) for i in (root - 2, root - 1)]


def polarize(g, marks, d, par, rng):
    rows = [[] for _ in range(g.nv)]
    parity = {}
    for j, ends in enumerate(g.edges):
        tail = 0 if j in marks else rng.randrange(2)
        for i, v in enumerate(ends):
            parity[j, i] = (tail + i * (d + 1)) % 2
            if j not in marks:
                rows[v].append((j, i))
    for v, row in enumerate(rows):
        rng.shuffle(row)
        target = d if v < g.nv - 3 else par[v - g.nv]
        parity[v] = (target + sum(parity[x] for x in row)) % 2
        row.insert(rng.randrange(len(row) + 1), v)
    for v, j in zip((-3, -2), marks, strict=True):
        rows[v].append((j, 0))
    rows[-1][:0] = [(j, 1) for j in marks]
    return rows, parity


def composed(g, f, rows, parity, d, x, y):
    a, b, root = range(g.nv - 3, g.nv)
    inside = set(f.VA)
    bit = tuple(i in inside for i in (a, b, root))
    p = 1 - d
    # Move the right side of the common-root identity to the left.
    signs = {
        (0, 1, 1): ("XY", p * (1 + x)),
        (1, 0, 1): ("YX", 1 + x * y + p * y),
        (1, 1, 1): ("QH", p),
        (1, 0, 0): ("QX", p),
        (0, 1, 0): ("QY", p + x),
        (0, 0, 1): ("QB", p + x + y),
    }
    assert bit != (1, 1, 0), "two parallel outer marks must vanish"
    if not any(bit):
        return "curvature", None
    channel, power = signs[bit]
    u, word = wick([rows[i] for i in f.VA], f.A, parity)
    outer = [word if v == f.rA else rows[v] for v in f.VO]
    w, letters = wick(outer, f.out, parity)
    assert sorted(letters) == list(range(g.nv))
    return channel, (-1) ** power * u * w * bv.perm_sign(
        [v for v in letters if parity[v]]
    )


def case(g, h, t, seed, jet):
    rng = Random(seed)
    g, marks = two_marks(g, rng)
    d = (h + t) % 2
    ins = {}
    if jet:
        i = rng.choice([e for e in range(g.ne) if e not in marks])
        ins[i, rng.randrange(h)] = 1
    lam = [[Fraction(rng.randint(-6, 6)) for i in range(h)] for _ in range(g.nv - 1)]
    values = []
    for a in bv.faces(g, h + t):
        f, val = face_value(g, a, h, t, lam, ins, rng, Counter())
        if val:
            val *= normalize(f.GA, h, t) * normalize(f.GO, h, t)
            values.append((f, val))
    assert len(values) > 1
    counts = Counter()
    for par in product(range(2), repeat=3):
        x, y, _ = par
        inputs, parity = polarize(g, marks, d, par, rng)
        whole, letters = wick(inputs, range(g.ne), parity)
        assert letters == list(range(g.nv))
        ratios = set()
        result = Counter()
        curvature = 0
        for f, v in values:
            chan, co = composed(g, f, inputs, parity, d, x, y)
            standard = whole * f.eps ** (1 + d) * f.piV**d
            if co is None:
                # Sum from the pure-interaction equation before imposing it.
                curvature += standard * v
            else:
                ratios.add(co * standard)
                result[chan] += co * v
        assert len(ratios) == 1, (h, t, par, ratios, result)
        assert sp.expand(sum(result.values()) + ratios.pop() * curvature) == 0
        for name, value in result.items():
            if sp.expand(value) != 0:
                counts[name] += 1
        counts["terms"] += len(values)
    return counts


def main():
    counts = Counter()
    order = ["XY", "YX", "QH", "QX", "QY", "QB"]
    for h, t, n in (
        (2, 0, 1),
        (3, 0, 1),
        (4, 0, 1),
        (5, 0, 1),
        (2, 0, 2),
        (3, 0, 2),
        (1, 1, 2),
        (2, 1, 2),
        (3, 1, 2),
    ):
        D = h + t
        g = (
            polygon(D + 2)
            if n == 1
            else theta(1, D, D + 1)[0]
            if not t
            else theta(2, D, D)[0]
        )
        total = Counter()
        for j in range(4):
            total.update(case(g, h, t, 2026 + 20 * h + j, j % 2))
        counts.update(total)
        print(
            "H,T,n",
            h,
            t,
            n,
            "signed contributions",
            total["terms"],
            "nonzero channels",
            [total[z] for z in order],
            flush=True,
        )
    assert all(counts[z] > 0 for z in order)
    print("all terms", counts["terms"], "channel order", order)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
