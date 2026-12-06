"""Exact C^4 polygon, theta and three-loop kernels in four-source determinants."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "explore/taxonomy/qn-holomorphic"))
from htk import Graph
from htk.series import series_chains
from rgraphs import rooted_trees


def sign(order):
    return (-1) ** sum(x > y for i, x in enumerate(order) for y in order[i + 1:])


@cache
def graphs(order):
    return tuple(Diagram(order, i, spec) for i, spec in enumerate(rooted_trees(4, order), 1))


class Diagram:
    def __init__(self, order, number, spec):
        self.order = order
        self.name = f"G{order}.{number}" if order else "Q0"
        self.graph = Graph(spec["nb"] + 1, spec["edges"])
        self.aut = spec["aut"]
        self.spokes = tuple(i for i, (_, v) in enumerate(self.graph.edges) if v == self.graph.root)
        self.outputs = tuple(v for v in range(self.graph.root) if self.graph.degree(v) == 2)
        if not order:
            self.outputs = (0, 1)  # the two ordered fields at the classical cubic vertex


def chains_of(g):
    """Orient each outer chain toward the root and the middle chain from left to right."""
    root = g.root
    if g.loops == 1:
        vertices, edges = [root], []
        while len(edges) < g.ne:
            i = next(i for i, e in enumerate(g.edges) if vertices[-1] in e and i not in edges)
            u, v = g.edges[i]
            vertices.append(v if u == vertices[-1] else u)
            edges.append(i)
        return [(tuple(vertices), tuple(edges))]
    chains = []
    for chain in series_chains(g):
        vs, es = chain.vertices, chain.edges
        if vs[0] == root or (vs[-1] != root and vs[0] > vs[-1]):
            vs, es = vs[::-1], es[::-1]
        chains.append((vs, es))
    return sorted(chains, key=lambda pair: (pair[0][-1] != root, pair[0][0], pair[1]))


@cache
def simplex_moment(exponents):
    return Fraction(prod(factorial(i) for i in exponents),
                    factorial(len(exponents) - 1 + sum(exponents)))


@cache
def linear_moment(base, supports):
    """Integrate barycentric subset sums against the specified monomial."""
    if not supports:
        return simplex_moment(base)
    value = 0
    for j in supports[0]:
        power = list(base)
        power[j] += 1
        value += linear_moment(tuple(power), supports[1:])
    return value


class Chart:
    def __init__(self, diagram):
        self.diagram = diagram
        g, n = diagram.graph, diagram.order
        self.chains = chains_of(g)
        lengths = [len(es) for _, es in self.chains]
        blocks = [(0,) * length for length in lengths]
        # (source slot, sign, barycentric factors). A factor is a block and its support.
        left, right = [], []
        self.currents = {}
        if n == 1:
            cycles, variable, self.columns = [(1,)], (), ()
        elif n == 2:
            assert len(lengths) == 3 and max(lengths) <= 4
            cycles, variable = [(1, 0), (0, 1), (-1, -1)], (0, 1)
            weights = len(blocks)
            blocks.append(tuple(4 - l for l in lengths))
        elif n == 3:
            assert len(lengths) == 5 and max(lengths[:4]) <= 4
            vs = [v for v, es in self.chains]
            assert vs[0][0] == vs[1][0] == vs[4][0]
            assert vs[2][0] == vs[3][0] == vs[4][-1] and vs[4][-1] != g.root
            cycles = [(1, 0, -1), (-1, 0, 0), (0, 1, 1), (0, -1, 0), (0, 0, 1)]
            variable = (0, 1, 2, 2)
            triangle = len(blocks)
            blocks.append((sum(lengths[:2]) - 5, sum(lengths[2:4]) - 5, lengths[4] - 1))
            blocks.extend(tuple(4 - l for l in lengths[i:i + 2]) for i in (0, 2))
        else:
            raise ValueError("The C^4 charts cover orders one through three.")
        assert all(k >= 0 for block in blocks for k in block)
        self.blocks = tuple(blocks)
        fixed, fixed_positions, averages, edge_order = [], [], [], []
        for c, ((vs, es), cycle) in enumerate(zip(self.chains, cycles, strict=True)):
            offset = len(edge_order)
            edge_order.extend(es)
            averages.append(offset)
            for k, v in enumerate(vs[1:-1], 1):
                slot = diagram.outputs.index(v)
                fixed.append((slot, cycle))
                fixed_positions.append(offset + k)
                tail = ((c, tuple(range(k, len(es)))),)
                head = ((c, tuple(range(k))),)
                if n == 1:
                    for j, edge in enumerate(es):
                        if edge in diagram.spokes:
                            orient = 1 if g.edges[edge][0] == vs[j] else -1
                            self.currents.setdefault(edge, []).append(
                                (slot, orient if k <= j else -orient, head if k <= j else tail))
                elif n == 2:
                    left.append((slot, 1, tail))
                    self.currents.setdefault(es[-1], []).append((slot, 1, head))
                elif c < 2 or c == 4:
                    left.append((slot, 1, tail))
                    if c == 4:
                        right.append((slot, 1, head))
                else:
                    right.append((slot, 1, tail))
                if n == 3 and c < 4:
                    self.currents.setdefault(es[-1], []).append((slot, 1, head))
        omit = averages[-1]
        permutation = fixed_positions + averages[:-1]
        self.orientation = (sign(edge_order) * (-1) ** omit * sign(permutation)
                            * (-1) ** (n * (n + 1) // 2))
        if n == 2:
            self.columns = (left, left)
            for c, (_, es) in enumerate(self.chains):
                self.currents.setdefault(es[-1], []).extend(
                    (v, s, f + ((weights, (c,)),)) for v, s, f in left)
        elif n == 3:
            def weighted(terms, support):
                return [(v, s, f + ((triangle, support),)) for v, s, f in terms]
            self.columns = (weighted(left, (1, 2)) + weighted(right, (1,)),
                            weighted(left, (0,)) + weighted(right, (0, 2)), left, right)
            for c, (_, es) in enumerate(self.chains[:4]):
                split = (triangle + 1 + c // 2, (c % 2,))
                self.currents.setdefault(es[-1], []).extend(
                    (v, s, f + (split,)) for v, s, f in self.columns[c // 2])
        self.partitions = []
        choices = [[(r, s) for r, s in enumerate(cycle) if s] for _, cycle in fixed]
        for assignment in product(*choices):
            rows = tuple(r for r, _ in assignment) + variable
            if any(rows.count(r) != 4 for r in range(n)):
                continue
            coefficients = self.orientation * sign(rows) * prod(s for _, s in assignment)
            groups = [tuple(pos for pos, r in enumerate(rows) if r == i) for i in range(n)]
            self.partitions.append((groups, coefficients))
        self.fixed = tuple(v for v, cycle in fixed)

    def weight(self, factors):
        by_block = [[] for block in self.blocks]
        for c, support in factors:
            by_block[c].append(support)
        return prod(linear_moment(base, tuple(sorted(f)))
                    for base, f in zip(self.blocks, by_block, strict=True))

    def terms(self, spoke=-1, degree=0, measure=None, *, marked_edges=()):
        """Keys consist of sorted four-brackets and ordered marked source slots."""
        if degree:
            if marked_edges:
                raise ValueError("Use an edge word or one repeated spoke.")
            marked_edges = (spoke,) * degree
        if any(edge not in self.currents for edge in marked_edges):
            raise ValueError("No current chart for the requested edge.")
        factors = self.columns + tuple(self.currents[e] for e in marked_edges)
        moments = {}
        coefficients = Counter()
        for selection in product(*factors):
            sources = self.fixed + tuple(v for v, s, f in selection[:len(self.columns)])
            marks = tuple(v for v, s, f in selection[len(self.columns):])
            valid = []
            for groups, multiplier in self.partitions:
                brackets = [tuple(sources[pos] for pos in group) for group in groups]
                if any(len(set(b)) < 4 for b in brackets):
                    continue
                s = multiplier * prod(sign(b) for b in brackets)
                key = (tuple(sorted(tuple(sorted(b)) for b in brackets)), marks)
                valid.append((key, s))
            if valid:
                coords = tuple(sorted(f for v, s, fs in selection for f in fs))
                if coords not in moments:
                    moments[coords] = self.weight(coords) if measure is None else measure(coords)
                w = moments[coords] * prod(s for v, s, fs in selection)
                for key, s in valid:
                    coefficients[key] += s * w
        return {k: c for k, c in sorted(coefficients.items()) if c}


@cache
def chart(diagram):
    return Chart(diagram)


@cache
def kernel(diagram, spoke=-1, degree=0):
    return chart(diagram).terms(spoke, degree)


def det4(vectors):
    a, b, c, d = vectors
    def two(x, y, i, j):
        return x[i] * y[j] - x[j] * y[i]
    return (two(a,b,0,1)*two(c,d,2,3) - two(a,b,0,2)*two(c,d,1,3)
            + two(a,b,0,3)*two(c,d,1,2) + two(a,b,1,2)*two(c,d,0,3)
            - two(a,b,1,3)*two(c,d,0,2) + two(a,b,2,3)*two(c,d,0,1))


def value(terms, sources, components=()):
    @cache
    def bracket(b):
        return det4([sources[j] for j in b])
    return sum(c * prod(bracket(b) for b in brackets) *
               prod(sources[j][i] for j, i in zip(marks, components, strict=True))
               for (brackets, marks), c in terms.items())
