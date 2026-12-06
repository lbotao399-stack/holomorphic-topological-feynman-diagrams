"""Integrate a sourced subnetwork, retaining its original edge forms and Gaussian contacts."""

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, factorial, prod
from operator import index

from flint import fmpq_mat, fmpq_mpoly_ctx, fmpz_mat

from response import SchurResponse, multiaffine_columns, rational, scalar
from partial_integral import PositiveFibre
from htk.bulk_series import BulkSeriesBudgetExceeded
from htk.topological_polynomial import source_vectors


def polynomial_determinant(rows, one):
    """Bareiss elimination in the exact multivariate polynomial ring."""
    matrix = [list(row) for row in rows]
    if not matrix:
        return one
    previous, sign = one, 1
    while len(matrix) > 1:
        pivot = next((i for i, row in enumerate(matrix) if row[0]), None)
        if pivot is None:
            return one * 0
        if pivot:
            matrix[0], matrix[pivot] = matrix[pivot], matrix[0]
            sign *= -1
        top = matrix[0]
        following = []
        for row in matrix[1:]:
            entries = []
            for x, y in zip(row[1:], top[1:]):
                value, remainder = divmod(top[0] * x - row[0] * y, previous)
                if remainder:
                    raise ArithmeticError("Inexact local current determinant.")
                entries.append(value)
            following.append(entries)
        previous, matrix = top[0], following
    return sign * matrix[0][0]


class NetworkFibre:
    """Local integration of D(t) times original currents at fixed exterior times.

    None selects an integrated resistance. All fixed resistances are positive.
    All topological momenta vanish. At T=1, contact_order selects how
    many conditional Dirichlet Wick contractions to keep before integrating.
    """

    def __init__(
        self,
        graph,
        sources,
        interior,
        times,
        *,
        H=None,
        T=0,
        groups=None,
        max_nodes=65536,
        max_minors=100000,
        max_sectors=50000,
    ):
        self.graph = graph
        self.sources = source_vectors(graph, sources, H)
        self.h = len(self.sources[0]) if self.sources else 0
        self.t = index(T)
        self.n = graph.loops
        if self.n < 1 or self.t < 0 or graph.ne != 1 + self.n * (self.h + self.t):
            raise ValueError(
                "A positive-loop tight graph and nonnegative dimensions are required."
            )
        self.times = tuple(None if t is None else rational(t) for t in times)
        if len(self.times) != graph.ne or any(
            x is not None and x <= 0 for x in self.times
        ):
            raise ValueError(
                "Supply every original edge and fix positive exterior times."
            )
        self.local = tuple(e for e, t in enumerate(self.times) if t is None)
        fixed = tuple(e for e, t in enumerate(self.times) if t is not None)
        if not self.local or not fixed:
            raise ValueError(
                "Select local resistances and retain at least one exterior resistance."
            )
        self.omit = fixed[-1]
        self.max_sectors = max_sectors
        self.blocks = SchurResponse(graph, interior, groups=groups)
        self.context = fmpq_mpoly_ctx.get(
            tuple(f"s{j}" for j in range(len(self.local)))
        )
        self.one = self.context.constant(1)
        self.vanishes = self.t >= 2 or (self.t == 1 and self.n % 2 == 1)
        if self.vanishes:
            return
        if (
            2 ** len(self.local) > max_nodes
            or factorial(len(self.local) + 1) > max_sectors
        ):
            raise BulkSeriesBudgetExceeded(
                "The exact local resistance grid or sector atlas exceeds its budget."
            )
        if self.t and comb(graph.ne - 1, self.n) > max_minors:
            raise BulkSeriesBudgetExceeded(
                "The complete Gaussian exterior split exceeds the budget."
            )
        self.cycles = graph.cycle_matrix()
        self._recover()

    def _recover(self):
        graph = self.graph
        columns = [("tree",), ("forest",)]
        columns += [("y", e, i) for e in range(graph.ne) for i in range(self.h)]
        pairs = list(combinations(range(graph.ne), 2)) if self.t else []
        columns += [(name, e, f) for name in ("total", "contact") for e, f in pairs]
        rows = []
        source = (
            fmpq_mat([[scalar(x) for x in row] for row in self.sources])
            if self.h
            else None
        )
        for mask in range(1 << len(self.local)):
            times = list(self.times)
            for j, e in enumerate(self.local):
                times[e] = Fraction(1 + ((mask >> j) & 1))
            g = [1 / t for t in times]
            tree, response, harmonic, contact = self.blocks.evaluate(g)
            weights = fmpq_mat(graph.ne, graph.ne)
            for e, value in enumerate(g):
                weights[e, e] = scalar(value)
            inner = self.blocks.inside_edges
            U = rational(tree) * prod(times)
            F = rational((inner.transpose() * weights * inner).det()) * prod(times)
            values = [U, F]
            if self.h:
                y = response * source
                values.extend(
                    U * rational(y[e, i])
                    for e in range(graph.ne)
                    for i in range(self.h)
                )
            total = harmonic + contact
            values.extend(U * rational(total[e, f]) for e, f in pairs)
            values.extend(F * rational(contact[e, f]) for e, f in pairs)
            rows.append(values)
        multiaffine_columns(rows, len(self.local))
        exponents = [
            tuple((mask >> j) & 1 for j in range(len(self.local)))
            for mask in range(len(rows))
        ]
        self.columns = {
            label: self.context.from_dict(
                {a: scalar(c) for a, c in zip(exponents, values) if c}
            )
            for label, values in zip(columns, zip(*rows))
        }

    def integrand(self, word=(), contact_order=None):
        word = tuple((index(e), index(i)) for e, i in word)
        if any(
            e not in range(self.graph.ne) or i not in range(self.h) for e, i in word
        ):
            raise ValueError(
                "A current insertion lies outside the original graph or source space."
            )
        if contact_order is not None:
            contact_order = index(contact_order)
            if self.t != 1 or contact_order not in range(self.n // 2 + 1):
                raise ValueError("Invalid number of conditional Gaussian contractions.")
        if self.vanishes:
            return self.one * 0, [(self.one, Fraction(1))]
        U, F = self.columns["tree",], self.columns["forest",]
        edges = tuple(e for e in range(self.graph.ne) if e != self.omit)
        pairs = self.n // 2 if self.t else 0
        degree = self.n if self.t else 0
        harmonic, conditional = {}, {}
        if self.t:
            for e, f in combinations(edges, 2):
                total = self.columns["total", e, f]
                if contact_order is None:
                    harmonic[e, f] = total
                else:
                    conditional[e, f] = U * self.columns["contact", e, f]
                    harmonic[e, f] = F * total - conditional[e, f]

        @cache
        def wick(chosen, k):
            if k < 0 or k > len(chosen) // 2 or len(chosen) % 2:
                return self.one * 0
            if not chosen:
                return self.one
            e = chosen[0]
            result = self.one * 0
            for j, f in enumerate(chosen[1:], 1):
                other = chosen[1:j] + chosen[j + 1 :]
                result += harmonic[e, f] * wick(other, k)
                if k:
                    result += conditional[e, f] * wick(other, k - 1)
            return result

        raw = self.one * 0
        for top in combinations(edges, degree):
            minor = (
                int(fmpz_mat([[row[e] for e in top] for row in self.cycles]).det())
                if self.t
                else 1
            )
            if not minor:
                continue
            hol = tuple(e for e in edges if e not in top)
            sign = (-1) ** sum(e > f for e in top for f in hol)
            if self.h == 1:
                determinant = int(
                    fmpz_mat([[row[e] for e in hol] for row in self.cycles]).det()
                )
                area = determinant * prod(
                    (self.columns["y", e, 0] for e in hol), start=self.one
                )
            else:
                area = polynomial_determinant(
                    [
                        [row[e] * self.columns["y", e, i] for e in hol]
                        for i in range(self.h)
                        for row in self.cycles
                    ],
                    self.one,
                )
            raw += sign * minor * area * wick(top, contact_order or 0)
        wick.cache_clear()
        raw *= scalar(Fraction((-1) ** self.omit, 2**pairs) / self.times[self.omit])
        for e, i in word:
            raw *= self.columns["y", e, i]
        powers = [
            (
                U,
                Fraction(self.h * (self.n + 1) + pairs + len(word))
                + Fraction(self.t, 2),
            )
        ]
        if contact_order is not None:
            powers.append((F, Fraction(pairs)))
        reduced = []
        for denominator, q in powers:
            while raw and q >= 1:
                quotient, remainder = divmod(raw, denominator)
                if remainder:
                    break
                raw, q = quotient, q - 1
            if q:
                reduced.append((denominator, q))
        if not reduced:
            reduced = [(self.one, Fraction(1))]
        return raw, reduced

    def integral(self, word=(), *, contact_order=None, max_terms=200000):
        numerator, denominators = self.integrand(word, contact_order)
        return PositiveFibre(
            numerator.to_dict(),
            [(p.to_dict(), q) for p, q in denominators],
            max_sectors=self.max_sectors,
            max_terms=max_terms,
        )
