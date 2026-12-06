"""Finite spanning-tree formula for holomorphic current moments on wheel-cored graphs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, prod
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]/"code"))
from htk import brute
from htk.conventions import sign_dy
from htk.treeflow import tree_flow
from wheel_terms import WheelReduction


class TreeFormula:
    """Columns are in original edge order and Kruskal chord/component order."""

    def __init__(self, graph, sources, *, max_tree_candidates=2_000_000):
        from htk.topological_polynomial import source_vectors
        self.graph = graph
        self.sources = source_vectors(graph, sources)
        h = len(self.sources[0]) if self.sources else 0
        if not h or not graph.is_connected() or not graph.loops or graph.ne != 1 + h * graph.loops:
            raise ValueError("A connected positive-loop tight holomorphic graph is required.")
        candidates = comb(graph.ne, graph.nv-1)
        if max_tree_candidates is not None and candidates > max_tree_candidates:
            raise ValueError(f"The tree construction requires checking {candidates} edge subsets.")
        self.sign = (-1)**(graph.ne-1) * graph.sigma()**h * sign_dy(graph.loops, h)
        self.omitted, self.flows, self.chords = [], [], []
        chords = graph.cotree()
        for tree in combinations(range(graph.ne), graph.nv-1):
            try:
                flow = tree_flow(graph, self.sources, tree)
            except ValueError:
                continue
            self.omitted.append(tuple(int(e not in tree) for e in range(graph.ne)))
            self.flows.append(flow)
            self.chords.append([1] + [fmpq(x.numerator, x.denominator) for e in chords for x in flow[e]])
        if not self.flows:
            raise ValueError("No spanning tree.")

    def check_point(self, times):
        """Compare the full covariance determinant and every current with the original graph."""
        times = list(map(Fraction, times))
        if len(times) != self.graph.ne or min(times) <= 0:
            raise ValueError("One positive resistance is needed per edge.")
        weights = [prod(x for x, keep in zip(times, b) if keep) for b in self.omitted]
        u = sum(weights)
        if u != brute.symanzik_U(self.graph, times):
            raise ArithmeticError("The tree partition function disagrees with Kirchhoff's determinant.")
        d = self.graph.ne
        h = len(self.sources[0])
        currents = brute.currents(self.graph, times, self.sources)
        for e in range(d):
            for j in range(h):
                if sum(w*f[e][j] for w, f in zip(weights, self.flows)) != u*currents[e][j]:
                    raise ArithmeticError("A tree-current average disagrees with the grounded Laplacian.")
        rational_weights = [fmpq(w.numerator, w.denominator) for w in weights]
        moment = fmpq_mat(self.chords).transpose() * fmpq_mat(
            [[w] + [w * x for x in b[:-1]] for w, b in zip(rational_weights, self.omitted)])
        logarithmic = self.sign * Fraction(str(moment.det())) / u**d
        density = brute.density(self.graph, times, self.sources).rational()
        if logarithmic != density*prod(times):
            raise ArithmeticError("Incorrect log-resistance Jacobian.")
        return density

    def coefficients(self, word=(), max_subsets=1_000_000):
        """Accumulate signed convergent powers. Pass None for unrestricted enumeration."""
        graph = self.graph
        subsets = comb(len(self.flows), graph.ne)
        if max_subsets is not None and subsets > max_subsets:
            raise ValueError(f"The explicit formula has {subsets} tree subsets before zero tests.")
        output = Counter()
        basis = [[1] + list(b[:-1]) for b in self.omitted]
        for rows in combinations(range(len(self.flows)), graph.ne):
            oriented = int(fmpz_mat([basis[i] for i in rows]).det())
            if not oriented:
                continue
            minor = fmpq_mat([self.chords[i] for i in rows]).det()
            weight = self.sign * oriented * Fraction(int(minor.p), int(minor.q))
            if weight:
                powers = tuple(map(sum, zip(*(self.omitted[i] for i in rows))))
                output[powers] += weight
        return self.insert(output, word)

    def insert(self, output, word):
        """Multiply an existing scalar numerator by any original-current numerators."""
        h = len(self.sources[0])
        for e, j in word:
            if e not in range(self.graph.ne) or j not in range(h):
                raise ValueError("An insertion is outside the original edge or component range.")
            lifted = Counter()
            for powers, weight in output.items():
                if weight:
                    for b, flow in zip(self.omitted, self.flows):
                        if flow[e][j]:
                            lifted[tuple(x+y for x, y in zip(powers, b))] += weight * flow[e][j]
            output = lifted
        return {a: c for a, c in output.items() if c}

    def integrate(self, word=(), max_subsets=1_000_000):
        word = tuple(word)
        terms = self.coefficients(word, max_subsets)
        return WheelReduction(self.graph.edges).integrate(terms.items(), self.graph.ne + len(word))
