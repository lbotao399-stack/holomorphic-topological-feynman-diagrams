"""Directed D^4 | S^13 coefficient at arbitrary rational momenta and finite input jets."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import factorial, lcm, prod
from pathlib import Path
from types import SimpleNamespace
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[2] / "circuit-general"
sys.path[:0] = [str(CORE / "high-four/lifts"), str(CORE / "cores")]
from minor import columns
from chart import current_minor
import wheel


def fan(src):
    """First chords of the four arcs. Ring and spoke polarities follow the proof."""
    assert len(src) == 13 and all(len(p) == 5 for p in src)
    cycles = []
    flow = []
    starts = (0, 3, 6, 9, 13)
    for i in range(4):
        v = tuple(int(i == j) for j in range(4))
        cycles.append(v)
        flow.append((0,) * 5)
        for p in src[starts[i]:starts[i+1]]:
            cycles.append(v)
            flow.append(tuple(a + b for a, b in zip(flow[-1], p)))
    for i, stop in enumerate([16, 3, 7, 11]):
        cycles.append(tuple(int(j == (i-1) % 4) - int(i == j) for j in range(4)))
        flow.append(flow[stop])
    return SimpleNamespace(n=4, N=21, C=list(zip(*cycles))), flow


def spokes(graph, flow, ctx):
    """Numerators of the four full currents over the common denominator U."""
    t = ctx.gens()
    zero = ctx.constant(0)
    U = zero
    currents = [[zero for _ in range(5)] for _ in range(4)]
    for ids in combinations(range(graph.N), 4):
        c = fmpz_mat([[r[e] for e in ids] for r in graph.C]).transpose()
        if not c.det():
            continue
        assert abs(c.det()) == 1
        mon = prod(t[e] for e in ids)
        U += mon
        routed = (c.inv() * fmpz_mat([flow[e] for e in ids])).tolist()
        for i in range(4):
            for h in range(5):
                currents[i][h] += int(routed[i][h]) * mon
    return U, [[U * flow[i-4][j] + currents[i][j] - currents[i-1][j]
                for j in range(5)] for i in range(4)]


def alternant(z, jets):
    """Odd inputs D_j at spokes k-j, summed over k = 0,...,3 with parity."""
    return sum((-1)**k * prod(z[(k-j) % 4][i] for j, word in enumerate(jets) for i in word)
               for k in range(4))


@cache
def reduce_core(q, powers):
    histogram, coefficient = wheel.indices(powers[4:], powers[:4], q)
    return histogram, Q(coefficient, prod(factorial(a-1) for a in powers))


def integrate(p, q):
    """Rim Dirichlet moments followed by the integer wheel formula."""
    grouped = Counter()
    for b, c in p.terms():
        assert sum(b) == 4*q-21
        powers = tuple(sum(b[a:d]) + d-a for a, d in ((0,4), (4,8), (8,12), (12,17)))
        powers += tuple(a+1 for a in b[-4:])
        grouped[powers] += int(c) * prod(factorial(a) for a in b)
    histograms = Counter()
    for powers, c in grouped.items():
        if c:
            histogram, coefficient = reduce_core(q, powers)
            histograms[histogram] += coefficient*c
    out = Counter()
    for histogram, c in histograms.items():
        if c:
            for weight, coefficient in wheel.period(q, histogram):
                out[weight] += coefficient*c
    assert set(out) <= {0, 3, 5}
    counts = [len(p), sum(map(bool, grouped.values())), sum(map(bool, histograms.values()))]
    return tuple(Q(out[w]) for w in (0,3,5)), counts


def diagrams(src):
    """Skip arcs ruled out by local dependence before expanding any determinants."""
    for s in range(13):
        rows = src[s:] + src[:s]
        if any(fmpz_mat(rows[i:j]).rank() < j-i for i, j in ((0,3),(3,6),(6,9),(9,13))):
            continue
        g, y = fan(rows)
        p = current_minor.numerator(g, rows, y, determinant=columns)
        if p:
            yield s, g, y, p


def coefficient(momenta, jets):
    """Return the coefficients of 1, zeta(3), zeta(5). Component indices start at zero."""
    assert len(jets) == 4
    scale = lcm(*(Q(x).denominator for row in momenta for x in row))
    src = [tuple(int(Q(x)*scale) for x in row) for row in momenta]
    degree = sum(map(len, jets))
    out = [Q(0)] * 3
    if jets[0] == jets[1] == jets[2] == jets[3]:
        return tuple(out)
    for _, graph, flow, p in diagrams(src):
        _, z = spokes(graph, flow, p.context())
        mark = alternant(z, jets)
        if mark:
            values, _ = integrate(p*mark, 9+degree)
            out = [x + a / scale**(20+degree) for x, a in zip(out, values)]
    return tuple(out)
