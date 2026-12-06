"""Exact fibre integrals for source-free trivalent stars and parallel boundary edges."""

from itertools import combinations
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "explore/nonSP/verify/k4_periods"))
from current_minor import polynomial_det


def integrate_blocks(polynomial, blocks):
    """Integrate independent coordinates of unit simplices; keep all other variables."""
    ctx = polynomial.context()
    combined = {}
    for monomial, coefficient in polynomial.terms():
        powers = list(monomial)
        for block in blocks:
            exponents = [powers[i] for i in block]
            coefficient *= fmpq(prod(factorial(k) for k in exponents),
                                factorial(len(block) + sum(exponents)))
            for i in block:
                powers[i] = 0
        key = tuple(powers)
        combined[key] = combined.get(key, 0) + coefficient
    return ctx.from_dict(combined)


class StarMeshFibre:
    """Edges point from each listed terminal into its star, or along a direct pair."""

    def __init__(self, elements):
        self.elements = tuple(tuple(element) for element in elements)
        incidence = {}
        for index, element in enumerate(self.elements):
            if len(element) not in (2, 3) or len(set(element)) != len(element):
                raise ValueError("Each element needs two or three distinct terminal labels.")
            for pair in combinations(sorted(element), 2):
                incidence.setdefault(pair, []).append(index)
        if not incidence:
            raise ValueError("An effective network needs a boundary edge.")
        self.incidence = dict(sorted(incidence.items()))
        self.dimension = sum(len(items) - 1 for items in self.incidence.values())
        self.blocks = []
        start = 0
        for items in self.incidence.values():
            end = start + len(items) - 1
            self.blocks.append(tuple(range(start, end)))
            start = end

    def currents(self, pair_currents, independent_shares, one):
        """Original currents over any exact coefficient ring in original element order."""
        if set(pair_currents) != set(self.incidence) or len(independent_shares) != self.dimension:
            raise ValueError("Supply every effective pair current and every independent share.")
        shares = {}
        for (pair, items), block in zip(self.incidence.items(), self.blocks):
            private = [independent_shares[i] for i in block]
            for index, share in zip(items, private + [one - sum(private)]):
                shares[index, pair] = share
        h = len(next(iter(pair_currents.values())))
        if not h or any(len(row) != h for row in pair_currents.values()):
            raise ValueError("Every effective current must have the same positive dimension.")
        original = []
        for index, element in enumerate(self.elements):
            endpoints = element[:1] if len(element) == 2 else element
            for p in endpoints:
                row = [0 * one for _ in range(h)]
                for q in element:
                    if p == q:
                        continue
                    pair = tuple(sorted((p, q)))
                    share = shares[index, pair] * (1 if p < q else -1)
                    row = [value + share * y for value, y in zip(row, pair_currents[pair])]
                original.append(row)
        return original

    def form(self, pair_currents, tangents, differentials, word=()):
        """Evaluate a pushed current form on ordered exterior tangents, fibre coordinates first."""
        dimension = self.dimension
        if len(differentials) != dimension + len(tangents):
            raise ValueError("The form degree must equal the fibre and test-tangent dimensions.")
        ctx = fmpq_mpoly_ctx.get(tuple(f"x{i}" for i in range(dimension)))
        one = ctx.constant(1)
        shares = ctx.gens()

        def lift(values):
            return {pair: [one * fmpq(str(value)) for value in row]
                    for pair, row in values.items()}

        currents = self.currents(lift(pair_currents), shares, one)
        for edge, component in (*differentials, *word):
            if not 0 <= edge < len(currents) or not 0 <= component < len(currents[edge]):
                raise ValueError("Original current slot out of range.")
        horizontal = [self.currents(lift(direction), shares, one) for direction in tangents]
        rows = []
        for edge, component in differentials:
            y = currents[edge][component]
            rows.append([y.derivative(i) for i in range(dimension)] +
                        [direction[edge][component] for direction in horizontal])
        minor = polynomial_det(rows, ctx) if rows else one
        for edge, component in word:
            minor *= currents[edge][component]
        return integrate_blocks(minor, self.blocks)(*([0] * dimension))
