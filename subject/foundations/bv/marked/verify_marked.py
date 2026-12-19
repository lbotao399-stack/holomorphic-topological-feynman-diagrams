"""Two-root identity with actual ordered Wick derivatives.

Each endpoint letter has its own name. This isolates a single composite
graph in the polarization of the interaction. The leftover letter at
each vertex carries a momentum and the remaining parity.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from random import Random
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / ".htp-root").exists())
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent)]
import bvlib as bv  # noqa: E402
from check_quadratic import face_value  # noqa: E402
from htk.graph import Graph, polygon, theta  # noqa: E402


def graph(g, rng):
    # Choose a genuine edge as the mark and put its two vertices last.
    mark = rng.randrange(g.ne)
    a, b = g.edges[mark]
    others = [v for v in range(g.nv) if v not in (a, b)]
    rng.shuffle(others)
    order = others + [a, b]
    edges = [(order.index(v), order.index(w)) for v, w in g.edges]
    edges = [
        (w, v) if j != mark and rng.randrange(2) else (v, w)
        for j, (v, w) in enumerate(edges)
    ]
    rng.shuffle(edges)
    return Graph(g.nv, edges), edges.index((g.nv - 2, g.nv - 1))


def words(g, mark, d, p, q, rng):
    endpoints = [[] for _ in range(g.nv)]
    parity = {}
    for j, (v, w) in enumerate(g.edges):
        a = 0 if j == mark else rng.randrange(2)
        for i, z in enumerate((v, w)):
            key = (j, i)
            parity[key] = (a + i * (d + 1)) % 2
            if j != mark:
                endpoints[z].append(key)
    for v, row in enumerate(endpoints):
        rng.shuffle(row)
        target = d if v < g.nv - 2 else p if v == g.nv - 2 else q
        parity[v] = (target + sum(parity[k] for k in row)) % 2
        row.insert(rng.randrange(len(row) + 1), v)
    endpoints[-2].append((mark, 0))
    endpoints[-1].insert(0, (mark, 1))
    return endpoints, parity


def wick(inputs, edges, parity):
    letters = [k for word in inputs for k in word]
    sign = 1
    for e in reversed(edges):
        for end in (1, 0):
            key = (e, end)
            idx = letters.index(key)
            if parity[key]:
                sign *= (-1) ** sum(parity[z] for z in letters[:idx])
            letters.pop(idx)
    return sign, letters


def nested(g, f, inputs, parity, d, p):
    # Compute each actual composition, including the marked product
    # sign, the parity of the spectator at the root and the curvature.
    a, b = g.nv - 2, g.nv - 1
    e = d ^ 1
    s, inside = wick([inputs[i] for i in f.VA], f.A, parity)
    outer = [v for v in range(a) if v not in f.VA]
    slots = [inputs[v] for v in outer]
    if a in f.VA and b in f.VA:
        channel = "Q(P)"
        s *= (-1) ** (p * e)
        slots.append(inside)
    elif a in f.VA:
        channel = "P(QA,B)"
        s *= -((-1) ** ((p + 1) * e))
        slots.extend([inside, inputs[b]])
    elif b in f.VA:
        channel = "P(A,QB)"
        s *= -((-1) ** (p + p * e + e))
        slots.extend([inputs[a], inside])
    else:
        channel = "curvature"
        # In the formula the collapsed functional follows all ordinary
        # interaction inputs. Reorder the kernel to this vertex order.
        s *= (-1) ** (p * e + d * sum(v > f.rA for v in outer))
        slots.extend([inside, inputs[a], inputs[b]])
    t, result = wick(slots, f.out, parity)
    assert sorted(result) == list(range(g.nv))
    odd = [v for v in result if parity[v]]
    return channel, s * t * bv.perm_sign(odd)


def normalize(x, h, t):
    return bv.tree_chi(x) ** (h + t) * (-1) ** (comb(h, 2) * comb(x.loops, 2))


def check(g, h, t, seed, word):
    D = h + t
    rng = Random(seed)
    g, mark = graph(g, rng)
    ins = {}
    if word:
        idx = next(e for e in range(g.ne) if e != mark)
        ins[idx, rng.randrange(h)] = 1
    lam = [[Fraction(rng.randint(-7, 7)) for _ in range(h)] for _ in range(g.nv - 1)]
    values = []
    for a in bv.faces(g, D):
        f, v = face_value(g, a, h, t, lam, ins, rng, Counter())
        if not v:
            continue
        v *= normalize(f.GA, h, t) * normalize(f.GO, h, t)
        values.append((f, v))
    assert len(values) > 1
    controls = Counter()
    for p, q in product((0, 1), repeat=2):
        inputs, parity = words(g, mark, D % 2, p, q, rng)
        whole, _ = wick(inputs, range(g.ne), parity)
        # Compare the signed sum directly and also the shuffles per face.
        terms = Counter()
        ratios = set()
        for f, v in values:
            channel, s = nested(g, f, inputs, parity, D % 2, p)
            terms[channel] += s * v
            ratios.add(s * whole * (f.eps ** (D + 1)) * (f.piV**D))
        assert len(ratios) == 1, (h, t, p, q, ratios)
        assert sp.expand(sum(terms.values())) == 0, terms
        for channel, v in terms.items():
            if sp.expand(v) != 0:
                controls[channel] += 1
    return len(values), controls


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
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
        (4, 1, 2),
    ):
        D = h + t
        # Each is a one-edge subdivision of a tight graph.
        g = (
            polygon(D + 2)
            if n == 1
            else theta(1, D, D + 1)[0]
            if not t
            else theta(2, D, D)[0]
        )
        tests = 0
        controls = Counter()
        for i in range(4):
            count, c = check(g, h, t, 2000 + 10 * h + i, bool(i % 2))
            tests += 4 * count
            controls.update(c)
        print(
            "H,T,n",
            h,
            t,
            n,
            "nonzero signed faces",
            tests,
            "one-channel flips detected",
            [controls[k] for k in ("Q(P)", "P(QA,B)", "P(A,QB)", "curvature")],
            flush=True,
        )
        assert all(controls[k] > 0 for k in ("Q(P)", "P(QA,B)", "P(A,QB)", "curvature"))


if __name__ == "__main__":
    main()
