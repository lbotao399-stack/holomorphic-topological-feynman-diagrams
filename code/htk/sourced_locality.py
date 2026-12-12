"""Exact subnetwork elimination with Fourier sources and original currents.

The Gaussian is exp(-x^t Lambda x + 2 i kappa^t x).  A moment of r
topological currents is stored after removal of i**r.  Its Wick pairs
therefore have minus the real covariance.  No original edge is removed
from the observable map when an internal vertex is integrated out.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import prod

from flint import fmpq, fmpq_mat

from .graph import Graph
from .linalg import basic_coefficient, det, one_form, wedge_all
from .topological_polynomial import source_vectors


def _q(value):
    if isinstance(value, fmpq):
        return value
    value = Fraction(value)
    return fmpq(value.numerator, value.denominator)


def _fraction(value):
    return Fraction(int(value.numerator), int(value.denominator))


def _matrix(rows, columns, entries=()):
    entries = list(entries)
    return fmpq_mat(rows, columns, [_q(v) for v in entries]) if entries else fmpq_mat(rows, columns)


def _block(matrix, rows, columns):
    return fmpq_mat(len(rows), len(columns), [matrix[i, j] for i in rows for j in columns])


def _trace(matrix):
    return sum((matrix[i, i] for i in range(matrix.nrows())), fmpq(0))


def fourier_moment(slots, means, covariance):
    """The coefficient of i**len(slots) in the indicated Gaussian moment.

    slots are (original_edge, real_coordinate).  Distinct real coordinates
    are independent.  Repeated original edges are allowed.
    """
    slots = tuple((int(e), int(mu)) for e, mu in slots)

    @lru_cache(None)
    def visit(indices):
        if not indices:
            return Fraction(1)
        edge, coordinate = indices[0]
        rest = indices[1:]
        answer = means[edge][coordinate] * visit(rest)
        for j, (other, other_coordinate) in enumerate(rest):
            if coordinate == other_coordinate:
                answer -= covariance[edge][other] * visit(rest[:j] + rest[j + 1:])
        return answer

    return visit(slots)


class SourcedGaussianNetwork:
    """A grounded graph Gaussian and its retained original-edge observables.

    All arithmetic is rational.  The deterministic holomorphic current is
    treated with the same source-transfer map as the Fourier mean.  Calls
    to eliminate return new objects; the input network is not mutated.
    """

    def __init__(self, graph, times, sources, momenta, *, H, T):
        if not isinstance(graph, Graph) or not graph.is_connected():
            raise ValueError("a connected htk Graph is required")
        if int(H) != H or int(T) != T or H < 0 or T < 0:
            raise ValueError("H and T must be nonnegative integers")
        self.graph, self.H, self.T = graph, int(H), int(T)
        self.times = tuple(Fraction(t) for t in times)
        if len(self.times) != graph.ne or any(t <= 0 for t in self.times):
            raise ValueError("one strictly positive rational time is required per edge")
        holomorphic = source_vectors(graph, sources, H=self.H)
        fourier = source_vectors(graph, momenta, H=self.T)
        self.vertices = tuple(range(graph.nv - 1))
        incidence = _matrix(graph.ne, graph.nv - 1, (v for row in graph.incidence() for v in row))
        self.edge_map = _matrix(graph.ne, graph.nv - 1,
                                (incidence[e, v] / _q(self.times[e])
                                 for e in range(graph.ne) for v in self.vertices))
        self.laplacian = incidence.transpose() * self.edge_map
        self.holomorphic_sources = _matrix(graph.nv - 1, self.H,
                                           (v for row in holomorphic for v in row))
        self.fourier_sources = _matrix(graph.nv - 1, self.T,
                                       (v for row in fourier for v in row))
        self.holomorphic_offset = fmpq_mat(graph.ne, self.H)
        self.fourier_offset = fmpq_mat(graph.ne, self.T)
        self.dirichlet_covariance = fmpq_mat(graph.ne, graph.ne)
        self.dirichlet_energy = fmpq(0)
        self.determinant_factor = fmpq(1)
        self.steps = ()

    def eliminate(self, vertices):
        """Integrate these non-root vertices, retaining every original edge.

        A subnetwork's interior may be supplied all at once.  Disjoint or
        nested interiors can instead be eliminated successively.
        """
        chosen = tuple(vertices)
        if len(set(chosen)) != len(chosen) or any(v not in self.vertices for v in chosen):
            raise ValueError("elimination vertices must be distinct retained non-root vertices")
        if not chosen:
            return self
        internal = [i for i, v in enumerate(self.vertices) if v in set(chosen)]
        retained = [i for i, v in enumerate(self.vertices) if v not in set(chosen)]
        all_edges = list(range(self.graph.ne))
        A = _block(self.laplacian, internal, internal)
        inverse = A.inv()
        cross = _block(self.laplacian, internal, retained)
        extension = -inverse * cross
        internal_map = _block(self.edge_map, all_edges, internal)
        output = object.__new__(SourcedGaussianNetwork)
        output.graph, output.H, output.T, output.times = self.graph, self.H, self.T, self.times
        output.vertices = tuple(self.vertices[i] for i in retained)
        output.laplacian = (_block(self.laplacian, retained, retained)
                            - cross.transpose() * inverse * cross)
        output.edge_map = _block(self.edge_map, all_edges, retained) + internal_map * extension
        hol_i = _block(self.holomorphic_sources, internal, list(range(self.H)))
        real_i = _block(self.fourier_sources, internal, list(range(self.T)))
        output.holomorphic_sources = (_block(self.holomorphic_sources, retained, list(range(self.H)))
                                      + extension.transpose() * hol_i)
        output.fourier_sources = (_block(self.fourier_sources, retained, list(range(self.T)))
                                  + extension.transpose() * real_i)
        output.holomorphic_offset = self.holomorphic_offset + internal_map * inverse * hol_i
        output.fourier_offset = self.fourier_offset + internal_map * inverse * real_i
        output.dirichlet_covariance = (self.dirichlet_covariance
                                       + internal_map * inverse * internal_map.transpose() / 2)
        output.dirichlet_energy = self.dirichlet_energy + _trace(real_i.transpose() * inverse * real_i)
        output.determinant_factor = self.determinant_factor * A.det()
        output.steps = self.steps + (tuple(self.vertices[i] for i in internal),)
        return output

    def eliminate_subnetwork(self, edges):
        """Integrate the interior of an original edge subnetwork.

        Terminals are its vertices incident to an edge in the complement.
        The grounded root is always a boundary vertex, including when the
        selected subnetwork is the whole graph.
        """
        edges = tuple(edges)
        if len(set(edges)) != len(edges) or any(e < 0 or e >= self.graph.ne for e in edges):
            raise ValueError("invalid original subnetwork edges")
        selected = set(edges)
        inside = {v for e in selected for v in self.graph.edges[e]}
        outside = {v for e in range(self.graph.ne) if e not in selected for v in self.graph.edges[e]}
        outside.add(self.graph.root)
        internal = sorted(inside - outside)
        return self.eliminate(internal)

    def complete(self):
        return self.eliminate(self.vertices)

    def data(self):
        """Complete Gaussian data, still indexed by the original edges."""
        completed = self.complete()
        return {
            "holomorphic_currents": [[_fraction(v) for v in row] for row in completed.holomorphic_offset.tolist()],
            "fourier_means": [[_fraction(v) for v in row] for row in completed.fourier_offset.tolist()],
            "covariance": [[_fraction(v) for v in row] for row in completed.dirichlet_covariance.tolist()],
            "energy": _fraction(completed.dirichlet_energy),
            "determinant": _fraction(completed.determinant_factor),
        }

    def moment(self, slots):
        data = self.data()
        slots = tuple(slots)
        if any(not 0 <= e < self.graph.ne or not 0 <= mu < self.T for e, mu in slots):
            raise ValueError("invalid original topological-current slot")
        return fourier_moment(slots, data["fourier_means"], data["covariance"])

    def form(self):
        """Original Fourier heat form with exp(-energy) and U power removed.

        The coefficient of i**(loops*T) is returned.  Every omitted-edge
        coefficient is retained, so orientation is not chosen by this API.
        """
        data = self.data()
        cycles, n, edges = self.graph.cycle_matrix(), self.graph.loops, self.graph.ne
        forms = []
        for mu in range(self.T):
            coefficients = {}
            for selected in combinations(range(edges), n):
                minor = det([[row[e] for e in selected] for row in cycles])
                if minor:
                    value = minor * fourier_moment(tuple((e, mu) for e in selected),
                                                   data["fourier_means"], data["covariance"])
                    if value:
                        coefficients[sum(1 << e for e in selected)] = value
            forms.append(coefficients)
        for a in range(self.H):
            for row in cycles:
                forms.append(one_form([row[e] * data["holomorphic_currents"][e][a]
                                       for e in range(edges)]))
        return wedge_all(forms)

    def density(self, word=()):
        """Exact factored finite-cutoff density on an admissible-degree graph.

        The actual density is i**phase_power * coefficient * exp(-energy)
        / kirchhoff**power.  word retains the original (edge, holomorphic
        coordinate) insertions with the positive-current convention.
        """
        if self.graph.ne != (self.H + self.T) * self.graph.loops + 1:
            raise ValueError("a top-degree heat form is required")
        data = self.data()
        word = tuple(word)
        if any(not 0 <= e < self.graph.ne or not 0 <= a < self.H for e, a in word):
            raise ValueError("invalid original holomorphic-current insertion")
        coefficient = basic_coefficient(self.form(), self.times)
        coefficient *= prod((data["holomorphic_currents"][e][a] for e, a in word), start=Fraction(1))
        return {
            "coefficient": coefficient,
            "kirchhoff": data["determinant"] * prod(self.times),
            "power": self.H + Fraction(self.T, 2),
            "energy": data["energy"],
            "phase_power": self.graph.loops * self.T % 4,
        }
