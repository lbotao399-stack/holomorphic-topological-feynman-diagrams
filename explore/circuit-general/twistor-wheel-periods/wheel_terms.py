"""Integrate strict scalar monomials by series and parallel reductions to a wheel."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import factorial, prod
from operator import index
from pathlib import Path
import sys

import networkx as nx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"nonSP/verify/full_ward"))
from wheel_residues import indices, period


class WheelReduction:
    """One sequence of scalar graph moves in the supplied edge order."""

    def __init__(self, edges):
        self.edges = tuple(tuple(sorted(edge)) for edge in edges)
        live = dict(enumerate(self.edges))
        next_id = len(live)
        self.moves = []
        while live:
            vertices = defaultdict(list)
            pairs = defaultdict(list)
            for e, (u, v) in live.items():
                if u == v:
                    raise ValueError("A self loop has no supported strict wheel reduction.")
                pairs[u, v].append(e)
                vertices[u].append(e)
                vertices[v].append(e)
            if len(vertices) == 2:
                self.core = "SP"
                self.order = tuple(live)
                return
            parallel = next((group for group in pairs.values() if len(group) > 1), None)
            if parallel:
                i, j = parallel[:2]
                merged = live[i]
                kind = "parallel"
            else:
                middle = next((v for v, group in vertices.items() if len(group) == 2), None)
                if middle is None:
                    break
                i, j = vertices[middle]
                merged = tuple(sorted(v for e in (i, j) for v in live[e] if v != middle))
                kind = "series"
            self.moves.append((kind, i, j))
            del live[i], live[j]
            live[next_id] = merged
            next_id += 1
        network = nx.Graph(live.values())
        spokes = len(network)-1
        if spokes < 3 or len(live) != 2*spokes:
            raise ValueError("The scalar core is outside the wheel family.")
        edge_id = {edge: e for e, edge in live.items()}
        for hub in sorted(v for v in network if network.degree(v) == spokes):
            rim = network.subgraph([v for v in network if v != hub])
            if not nx.is_connected(rim) or any(degree != 2 for _, degree in rim.degree()):
                continue
            cycle = nx.cycle_basis(rim)[0]
            ordered = [(hub, v) for v in cycle]
            ordered += [(v, cycle[(j+1) % spokes]) for j, v in enumerate(cycle)]
            self.core = "K4" if spokes == 3 else "W%d" % spokes
            self.order = tuple(edge_id[tuple(sorted(edge))] for edge in ordered)
            return
        raise ValueError("A wheel hub and rim could not be identified.")

    def integrate(self, terms, q):
        """Sum (positive integer power vector, rational coefficient) in exact channels."""
        q = index(q)
        gamma = [None] + [factorial(i-1) for i in range(1, 2*q+1)]
        grouped = Counter()
        for powers, coefficient in terms:
            if not coefficient:
                continue
            a = list(map(index, powers))
            if len(a) != len(self.edges) or any(k <= 0 or k >= q for k in a):
                raise ValueError("Expected strict powers on every original scalar edge.")
            factor = Fraction(coefficient)
            for kind, i, j in self.moves:
                left, right = a[i], a[j]
                if kind == "series":
                    merged = left + right
                    factor *= Fraction(gamma[left]*gamma[right], gamma[merged])
                else:
                    merged = left + right - q
                    factor *= Fraction(gamma[q-left]*gamma[q-right], gamma[q-merged])
                if not 0 < merged < q:
                    raise ArithmeticError("A proper scalar reduction violates strict convergence.")
                a.append(merged)
            last = tuple(a[i] for i in self.order)
            if self.core == "SP":
                if sum(q-k for k in last) != q:
                    raise ArithmeticError("The final parallel integral has the wrong degree.")
                grouped[()] += factor * Fraction(prod(gamma[q-k] for k in last), gamma[q])
            else:
                n = len(last)//2
                histogram, scale = indices(last[:n], last[n:], q)
                grouped[histogram] += factor * scale
        result = Counter()
        for histogram, coefficient in grouped.items():
            if coefficient:
                channels = period(q, histogram) if histogram else ((0, 1),)
                for weight, value in channels:
                    result[weight] += coefficient * value
        return {w: c for w, c in sorted(result.items()) if c}
