"""Sourced Schur currents and conditional Gaussian covariances on an original graph."""

from fractions import Fraction
from itertools import combinations
from math import prod
from operator import index
from pathlib import Path
import sys

from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "integrated-topological-locality"))
from star_response import StarResponse, rational, scalar


class TerminalNetwork:
    """Positive Dirichlet data in the shared basis of retained terminal voltages."""

    def __init__(self, rows, edges, inside, outside):
        self.edges, self.inside = tuple(edges), tuple(inside)
        self.inner = fmpq_mat(
            len(edges), len(inside), [rows[e][v] for e in edges for v in inside]
        )
        self.outer = fmpq_mat(
            len(edges), len(outside), [rows[e][v] for e in edges for v in outside]
        )
        self._last = None

    def boundary_data(self, g):
        values = tuple(g[e] for e in self.edges)
        if self._last and values == self._last[0]:
            return self._last[1]
        weighted = fmpq_mat(len(values), len(values))
        for i, v in enumerate(values):
            weighted[i, i] = v
        inner_current = weighted * self.inner
        if self.inside:
            block = self.inner.transpose() * inner_current
            inverse = block.inv()
            partition = block.det()
            injection = inner_current * inverse
            extension = -injection.transpose() * self.outer
        else:
            partition = scalar(1)
            injection = fmpq_mat(len(values), 0)
            extension = fmpq_mat(0, self.outer.ncols())
        terminal_current = weighted * (self.outer + self.inner * extension)
        schur = self.outer.transpose() * terminal_current
        local_contact = injection * inner_current.transpose()
        data = (partition, schur, extension, terminal_current, injection, local_contact)
        self._last = (values, data)
        return data


class SchurResponse:
    """Glue subnetworks by adding their sourced terminal admittances."""

    def __init__(self, graph, interior, *, groups=None):
        self.graph = graph
        inside = tuple(map(index, interior))
        if not inside or len(set(inside)) != len(inside):
            raise ValueError(
                "A nonempty list of distinct interior vertices is required."
            )
        if not graph.is_connected() or any(v < 0 or v >= graph.root for v in inside):
            raise ValueError("The connected graph must retain its grounded vertex.")
        outside = tuple(v for v in range(graph.root) if v not in inside)
        if not outside:
            raise ValueError(
                "At least two terminals, including the ground, are required."
            )
        self.inside, self.outside = inside, outside
        rows = graph.incidence()
        self.inside_edges = fmpq_mat([[row[v] for v in inside] for row in rows])
        groups = (
            (inside,)
            if groups is None
            else tuple(tuple(map(index, group)) for group in groups)
        )
        if sorted(v for group in groups for v in group) != sorted(inside) or not all(
            groups
        ):
            raise ValueError("Interior groups must partition the eliminated vertices.")
        owner = {v: i for i, group in enumerate(groups) for v in group}
        edge_groups = [[] for _ in range(len(groups) + 1)]
        for e, (u, v) in enumerate(graph.edges):
            choices = {owner[w] for w in (u, v) if w in owner}
            if len(choices) > 1:
                raise ValueError(
                    "An original edge connects interiors of separate subnetworks."
                )
            edge_groups[next(iter(choices), len(groups))].append(e)
        self.parts = [
            TerminalNetwork(rows, edges, vertices, outside)
            for edges, vertices in zip(edge_groups, groups + ((),))
            if edges
        ]

    def evaluate(self, conductances):
        g = tuple(map(scalar, conductances))
        if len(g) != self.graph.ne or min(g) <= 0:
            raise ValueError("One positive conductance per original edge is required.")
        port_count = len(self.outside)
        schur = fmpq_mat(port_count, port_count)
        source = fmpq_mat(len(g), self.graph.root)
        terminal_current = fmpq_mat(len(g), port_count)
        source_transfer = fmpq_mat(port_count, self.graph.root)
        for j, v in enumerate(self.outside):
            source_transfer[j, v] = 1
        contact = fmpq_mat(len(g), len(g))
        partition = scalar(1)
        for part in self.parts:
            local, boundary, extension, current, injection, covariance = (
                part.boundary_data(g)
            )
            partition *= local
            schur += boundary
            for i, v in enumerate(part.inside):
                for j in range(port_count):
                    source_transfer[j, v] = extension[i, j]
            for i, e in enumerate(part.edges):
                for j in range(port_count):
                    terminal_current[e, j] = current[i, j]
                for j, v in enumerate(part.inside):
                    source[e, v] = injection[i, j]
                for j, f in enumerate(part.edges):
                    contact[e, f] = covariance[i, j]
        saved = terminal_current * schur.inv()
        source += saved * source_transfer
        harmonic = saved * terminal_current.transpose()
        return partition * schur.det(), source, harmonic, contact


def multiaffine_columns(rows, dimension):
    """Evaluate on {1,2}^dimension to recover every ordinary monomial coefficient."""
    if len(rows) != 1 << dimension:
        raise ValueError("Incomplete two-point product grid.")
    for j in range(dimension):
        bit = 1 << j
        for mask in range(1 << dimension):
            if mask & bit:
                continue
            low, high = rows[mask], rows[mask | bit]
            rows[mask | bit] = [b - a for a, b in zip(low, high)]
            rows[mask] = [2 * a - b for a, b in zip(low, high)]
    return rows


class FourLoopResponse(StarResponse):
    """Feed a simultaneous interior elimination into the existing four-loop integrator."""

    def __init__(self, name, interior):
        self.interior = tuple(interior)
        super().__init__(
            name,
            centre=self.interior[0],
            max_terms=2_500_000,
            max_resident_terms=8_000_000,
        )

    def _response(self):
        self.blocks = SchurResponse(self.graph, self.interior)
        dimension = self.graph.ne
        pairs = list(combinations(range(dimension), 2))
        rows = []
        for mask in range(1 << dimension):
            g = [1 + ((mask >> j) & 1) for j in range(dimension)]
            partition, source, harmonic, contact = self.blocks.evaluate(g)
            covariance = harmonic + contact
            values = [partition]
            values.extend(
                partition * source[e, v]
                for e in range(dimension)
                for v in range(self.root)
            )
            values.extend(partition * covariance[e, f] for e, f in pairs)
            if any(v.q != 1 for v in values):
                raise ArithmeticError(
                    "An integral conductance polynomial has a nonintegral value."
                )
            rows.append([int(v.p) for v in values])
        multiaffine_columns(rows, dimension)
        # Multiplication by the product of original resistances after g=1/t
        # sends each square-free conductance monomial to the complementary one.
        exponents = [
            tuple(1 - ((mask >> j) & 1) for j in range(dimension))
            for mask in range(1 << dimension)
        ]
        polynomials = [
            self.context.from_dict({a: c for a, c in zip(exponents, column) if c})
            for column in zip(*rows)
        ]
        self.U = polynomials[0]
        currents = polynomials[1 : 1 + dimension * self.root]
        self.current_coefficients = [
            currents[e * self.root : (e + 1) * self.root] for e in range(dimension)
        ]
        self.covariance_numerators = dict(zip(pairs, polynomials[1 + len(currents) :]))
        self.check_current_identities()
        self.check_tree_polynomial()

    def stored_polynomials(self):
        return (
            [self.U, self.zero, self.one]
            + list(self.x)
            + [p for row in self.current_coefficients for p in row]
            + list(self.covariance_numerators.values())
            + [p for _, p, _, _ in self.exterior]
        )

    def contact_orders(self, times, sources):
        """Count Dirichlet contractions in the full original four-loop exterior form."""
        times = tuple(map(Fraction, times))
        partition, matrix, harmonic, contact = self.blocks.evaluate(
            [1 / t for t in times]
        )
        u = rational(partition) * prod(times)
        currents = matrix * fmpq_mat([[scalar(v)] for v in sources])
        values = [Fraction(0) for _ in range(3)]
        for hol, _, top, weight in self.exterior:
            i, j, k, l = top
            prefactor = (
                rational(weight)
                * prod(rational(currents[e, 0]) for e in hol)
                / (times[-1] * u)
            )
            for e, f, h, s in ((i, j, k, l), (i, k, j, l), (i, l, j, k)):
                first, second = rational(harmonic[e, f]), rational(harmonic[h, s])
                left, right = rational(contact[e, f]), rational(contact[h, s])
                values[0] += prefactor * first * second
                values[1] += prefactor * (first * right + left * second)
                values[2] += prefactor * left * right
        return u, values
