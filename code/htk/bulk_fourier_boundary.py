"""Complete rational enclosures of the original Fourier heat boundary.

The circuit route evaluates finite expressions on cells.  It never expands a
global current numerator or discards a Gaussian contact, heat face, source,
or original current insertion.  Polynomial construction is an optional fast
route; its resource limit cannot prevent the circuit representation.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import factorial, isqrt, prod

from . import brute
from .bulk_kernels import _check_admissible
from .bulk_momentum import FourierBulkKernel, _exp_minus, _outward, _sqrt_bounds
from .forest_cubes import CubeSeriesTerm, _Interval, _det_interval, _integer, _rational
from .linalg import det, inverse, shuffle_sign
from .topological_polynomial import BulkPolynomialBudgetExceeded, _q, source_vectors
from .treeflow import tree_flow

__all__ = ["ExactFourierBoundary", "ExactLocalFourierKernel",
           "FourierBoundaryEnclosure", "FourierBoundaryBudgetExceeded"]


class FourierBoundaryBudgetExceeded(RuntimeError):
    """An explicitly requested finite-grid budget was reached."""


@dataclass(frozen=True)
class FourierBoundaryEnclosure:
    lower: Fraction
    upper: Fraction
    level: int
    bits: int
    cells: int
    epsilon: Fraction
    upper_cutoff: Fraction
    tail_bound: Fraction
    phase_power: int
    method: str


def _minor(matrix, row, column):
    return [[entry for j, entry in enumerate(values) if j != column]
            for i, values in enumerate(matrix) if i != row]


def _interval_determinant(matrix, centre):
    # The row-multilinearity enclosure remains valid when the centre is
    # singular.  The subset expansion is additionally used through size 8.
    return _det_interval(matrix, centre, det(centre), 1 << 9)


class ExactFourierBoundary:
    """Exact boundary integral as convergent rational intervals.

    ``cutoffs=(epsilon, L)`` retains every face ``t_e=epsilon`` with the
    other original times in ``[epsilon,L]``.  ``L=None`` denotes no upper
    cutoff.  All outputs are the real coefficient of ``i**phase_power``.
    Sources and Fourier momenta are exact balanced rational vertex vectors.

    ``interval(level)`` refines every finite face into ``2**level`` pieces
    in each free coordinate.  On an unbounded boundary it requires an
    explicit ``upper_cutoff`` and includes the rigorous exterior tail.
    ``enclose(width)`` chooses the cutoff when necessary and refines until
    the requested rational width is reached.  Its optional limits raise
    rather than returning an incomplete integral.
    """

    def __init__(self, graph, sources, momenta, *, H, T, cutoffs, word=(),
                 method="auto", polynomial_options=None, mesh=None):
        self.graph = graph
        self.H = _integer(H, "holomorphic dimension")
        self.T = _integer(T, "topological dimension", 1)
        self.sources = tuple(map(tuple, source_vectors(graph, sources, H=self.H)))
        self.momenta = tuple(map(tuple, source_vectors(graph, momenta, H=self.T)))
        if not graph.is_connected() or graph.loops < 0 or graph.ne != (self.H+self.T)*graph.loops+1:
            raise ValueError("a connected tight bulk graph is required")
        _check_admissible(graph, self.H+self.T)
        if len(cutoffs) != 2:
            raise ValueError("cutoffs must be (epsilon, upper_cutoff)")
        self.epsilon = _rational(cutoffs[0])
        self.upper_cutoff = None if cutoffs[1] is None else _rational(cutoffs[1])
        if self.epsilon <= 0 or (self.upper_cutoff is not None and self.upper_cutoff < self.epsilon):
            raise ValueError("the cutoffs must satisfy 0 < epsilon <= upper_cutoff")
        self.word = tuple((_integer(e, "original edge"), _integer(a, "holomorphic index"))
                          for e, a in word)
        if any(e >= graph.ne or a >= self.H for e, a in self.word):
            raise ValueError("current slot outside the original graph/source vectors")
        if method not in ("auto", "circuit", "polynomial"):
            raise ValueError("method must be auto, circuit, or polynomial")
        self.requested_method = method
        self.mesh = ("dyadic" if self.upper_cutoff is None else "uniform") if mesh is None else mesh
        if self.mesh not in ("uniform", "dyadic"):
            raise ValueError("mesh must be uniform or dyadic")
        self.polynomial_options = dict(polynomial_options or {})
        self.method = None
        self.polynomial = None
        self._inserted = None
        self.fallback_reason = None
        self.phase_power = graph.loops*self.T % 4
        self.cycles = graph.cycle_matrix()
        self.particular = tree_flow(graph, [list(p)+list(h)
                                          for p, h in zip(self.momenta, self.sources)])
        self.original_current_slots = self.word
        self._cycle_minors = {}

    def prepare(self):
        if self.method is not None:
            return self
        if not self.graph.loops:
            # With one edge the numerator is constant and the face is a point.
            self.method = "single-edge"
            return self
        # Above nine edges a global polynomial is not required even as a
        # speculative first step.  The caller can explicitly request it.
        if self.requested_method == "polynomial" or (self.requested_method == "auto" and self.graph.ne <= 9):
            try:
                density = FourierBulkKernel(self.graph, self.sources, self.momenta,
                                            H=self.H, T=self.T, **self.polynomial_options)
                # The current word may exceed the budget even if the bare density fits.
                self._inserted = density.inserted(self.word)
            except BulkPolynomialBudgetExceeded as error:
                if self.requested_method == "polynomial":
                    raise
                self.fallback_reason = str(error)
            else:
                self.polynomial = density
                self.method = "polynomial"
                return self
        self.method = "circuit"
        return self

    def _cycle_minor(self, slots):
        if slots not in self._cycle_minors:
            self._cycle_minors[slots] = det([[row[e] for e in slots] for row in self.cycles])
        return self._cycle_minors[slots]

    def _circuit(self, lower, upper):
        graph, cycles = self.graph, self.cycles
        n = graph.loops
        times = [_Interval(a, b) for a, b in zip(lower, upper)]
        centre = [(a+b)/2 for a, b in zip(lower, upper)]
        # A short-resistance tree avoids subtracting two large particular
        # currents on distant cells.  Every such tree gives exactly the same
        # circuit solution; the oriented cycle basis remains unchanged.
        order = sorted(range(graph.ne), key=lambda e: (centre[e], e))
        tree = [order[e] for e in graph.permute_edges(order).spanning_tree()]
        particular = tree_flow(graph, [list(p)+list(h) for p, h in zip(self.momenta, self.sources)], tree)
        period = [[sum((row[e]*column[e]*times[e] for e in range(graph.ne)), _Interval.exact(0))
                   for column in cycles] for row in cycles]
        period_centre = brute.period_matrix(graph, centre, cycles)
        # U is a positive sum of cotree monomials, so its endpoint values
        # enclose its entire cell and stay strictly positive.
        determinant = _Interval(brute.symanzik_U(graph, lower, cycles),
                                brute.symanzik_U(graph, upper, cycles))
        inverse_centre = inverse(period_centre)
        inverse_bounds = [[(-1)**(r+s)*_interval_determinant(_minor(period, s, r),
                                                           _minor(period_centre, s, r))/determinant
                           for s in range(n)] for r in range(n)]
        right = [[sum((cycles[r][e]*times[e]*particular[e][a]
                       for e in range(graph.ne)), _Interval.exact(0))
                  for a in range(self.H+self.T)] for r in range(n)]
        right_centre = [[sum(cycles[r][e]*centre[e]*particular[e][a]
                            for e in range(graph.ne))
                        for a in range(self.H+self.T)] for r in range(n)]
        voltage = [[sum((inverse_bounds[r][s]*right[s][a] for s in range(n)), _Interval.exact(0))
                    for a in range(self.H+self.T)] for r in range(n)]
        voltage_centre = [[sum(inverse_centre[r][s]*right_centre[s][a] for s in range(n))
                           for a in range(self.H+self.T)] for r in range(n)]
        currents = [[particular[e][a]-sum((cycles[r][e]*voltage[r][a] for r in range(n)),
                                              _Interval.exact(0))
                     for a in range(self.H+self.T)] for e in range(graph.ne)]
        current_centre = [[particular[e][a]-sum(cycles[r][e]*voltage_centre[r][a] for r in range(n))
                          for a in range(self.H+self.T)] for e in range(graph.ne)]
        response = [[sum((cycles[r][e]*inverse_bounds[r][s]*cycles[s][f]
                          for r in range(n) for s in range(n)), _Interval.exact(0))/2
                     for f in range(graph.ne)] for e in range(graph.ne)]
        return currents, current_centre, response, determinant

    def _positive_box(self, lower, upper, marked):
        lower = tuple(map(_rational, lower))
        upper = tuple(map(_rational, upper))
        if len(lower) != self.graph.ne or len(upper) != self.graph.ne:
            raise ValueError("one interval is required on every original edge")
        if any(a <= 0 or a > b for a, b in zip(lower, upper)):
            raise ValueError("the original time intervals must be positive and ordered")
        marked = _integer(marked, "marked original edge")
        if marked >= self.graph.ne:
            raise ValueError("marked edge outside the original graph")
        return lower, upper, marked

    def _cofactor(self, lower, upper, marked):
        graph, cycles, n = self.graph, self.cycles, self.graph.loops
        if not n:
            c = graph.sigma() ** (self.H + self.T)
            c *= prod(self.particular[e][self.T + a] for e, a in self.word)
            return _Interval.exact(c) / _Interval(lower[0], upper[0]), _Interval.exact(1)
        currents, centre, response, determinant = self._circuit(lower, upper)

        @lru_cache(maxsize=None)
        def wick(slots, component):
            if not slots:
                return _Interval.exact(1)
            e, rest = slots[0], slots[1:]
            result = currents[e][component]*wick(rest, component)
            for j, f in enumerate(rest):
                result += response[e][f]*wick(rest[:j]+rest[j+1:], component)
            return result

        @lru_cache(maxsize=None)
        def partition(remaining, component):
            if component == self.T:
                entries = [[cycles[r][e]*currents[e][self.T+a] for e in remaining]
                           for a in range(self.H) for r in range(n)]
                midpoint = [[cycles[r][e]*centre[e][self.T+a] for e in remaining]
                            for a in range(self.H) for r in range(n)]
                return _interval_determinant(entries, midpoint)
            total = _Interval.exact(0)
            for positions in combinations(range(len(remaining)), n):
                slots = tuple(remaining[i] for i in positions)
                minor = self._cycle_minor(slots)
                if not minor:
                    continue
                rest = tuple(e for i, e in enumerate(remaining) if i not in positions)
                total += minor*shuffle_sign(positions, len(remaining))*wick(slots, component)*partition(rest, component+1)
            return total

        remaining = tuple(e for e in range(graph.ne) if e != marked)
        coefficient = (-1)**marked*partition(remaining, 0)/_Interval(lower[marked], upper[marked])
        coefficient *= prod((currents[e][self.T+a] for e, a in self.word), start=_Interval.exact(1))
        return coefficient, determinant

    def _energy_at(self, point):
        if not self.graph.loops:
            return point[0] * sum(k*k for k in self.momenta[0])
        inverse_period = inverse(brute.period_matrix(self.graph, point, self.cycles))
        n = self.graph.loops
        energy = Fraction(0)
        for a in range(self.T):
            right = [sum(self.cycles[r][e]*point[e]*self.particular[e][a]
                         for e in range(self.graph.ne)) for r in range(n)]
            voltage = [sum(inverse_period[r][s]*right[s] for s in range(n)) for r in range(n)]
            for e in range(self.graph.ne):
                current = self.particular[e][a]-sum(self.cycles[r][e]*voltage[r] for r in range(n))
                energy += point[e]*current**2
        return energy

    def point_data(self, times, *, marked=0):
        """Exact (rational coefficient, square-root radicand, damping energy).

        The full real density is coefficient * exp(-energy)/sqrt(radicand).
        This is an arithmetic control, not a numerical quadrature.
        """
        lower, upper, marked = self._positive_box(times, times, marked)
        coefficient, determinant = self._cofactor(lower, upper, marked)
        if coefficient.lower != coefficient.upper or determinant.lower != determinant.upper:
            raise ArithmeticError("a rational point unexpectedly has interval width")
        return (coefficient.lower/determinant.lower**(self.H+self.T//2),
                determinant.lower if self.T % 2 else Fraction(1),
                self._energy_at(lower))

    def density_interval(self, lower, upper, *, marked=0, bits=32):
        """Enclose the full phase-stripped density on an original time box."""
        lower, upper, marked = self._positive_box(lower, upper, marked)
        bits = _integer(bits, "bits", 1)
        coefficient, determinant = self._cofactor(lower, upper, marked)
        denominator = determinant**(self.H+self.T//2)
        if self.T % 2:
            denominator *= _Interval(_sqrt_bounds(determinant.lower, bits).lower,
                                     _sqrt_bounds(determinant.upper, bits).upper)
        # The minimum electrical energy is increasing in every resistance.
        energies = [self._energy_at(point) for point in (lower, upper)]
        damping = _Interval(_exp_minus(energies[1], bits).lower,
                            _exp_minus(energies[0], bits).upper)
        answer = coefficient*damping/denominator
        return _outward(answer.lower, answer.upper, bits+12)

    def tail_bound(self, upper_cutoff):
        """Absolute tail on all faces outside max(t)<=upper_cutoff."""
        upper_cutoff = _rational(upper_cutoff)
        if upper_cutoff < self.epsilon:
            raise ValueError("upper_cutoff must be at least epsilon")
        n, edges = self.graph.loops, self.graph.ne
        if not n:
            return Fraction()
        current_bounds = [sum(abs(row[a]) for row in self.sources) for a in range(self.H)]
        source_bound = prod(value**n for value in current_bounds)
        insertion_bound = prod(current_bounds[a] for _, a in self.word)
        partitions = factorial(edges-1)//factorial(n)**(self.H+self.T)
        previous, matchings = 1, 1
        for slots in range(2, n+1):
            previous, matchings = matchings, matchings+(slots-1)*previous
        gaussian = matchings**self.T*factorial((n*self.T+1)//2)
        root = isqrt(isqrt(upper_cutoff//self.epsilon))
        return Fraction(factorial(edges)*partitions*gaussian*4**(edges-1), root)*source_bound*insertion_bound

    def _base_segments(self, limit):
        if self.mesh == "uniform" or limit == self.epsilon:
            return [(self.epsilon, limit)]
        segments = []
        lower = self.epsilon
        while lower < limit:
            upper = min(2*lower, limit)
            segments.append((lower, upper))
            lower = upper
        return segments

    def _cell_count(self, limit, level):
        return self.graph.ne*(len(self._base_segments(limit))*(1 << level))**(self.graph.ne-1)

    def interval(self, level=0, *, bits=None, max_cells=None, upper_cutoff=None):
        """Enclose every complete face; no selected-cell result is accepted."""
        level = _integer(level, "refinement level")
        bits = max(32, level+16) if bits is None else _integer(bits, "bits", 1)
        if self.upper_cutoff is None:
            if upper_cutoff is None and not self.graph.loops:
                upper_cutoff = self.epsilon
            if upper_cutoff is None:
                raise ValueError("unbounded interval() requires an explicit upper_cutoff; enclose() chooses it")
            limit = _rational(upper_cutoff)
        elif upper_cutoff is not None and _rational(upper_cutoff) != self.upper_cutoff:
            raise ValueError("cannot change the stored finite upper cutoff")
        else:
            limit = self.upper_cutoff
        if limit < self.epsilon:
            raise ValueError("upper_cutoff must be at least epsilon")
        count, dimension = 1 << level, self.graph.ne-1
        base_segments = self._base_segments(limit)
        cells = self.graph.ne*(len(base_segments)*count)**dimension
        if max_cells is not None and cells > _integer(max_cells, "max_cells", 1):
            raise FourierBoundaryBudgetExceeded("the complete original heat boundary exceeds max_cells")
        self.prepare()
        if not self.graph.loops:
            # min(t) = epsilon fixes the only time even when L = epsilon.
            answer = self.epsilon * self.density_interval([self.epsilon], [self.epsilon], bits=bits)
        elif limit == self.epsilon:
            answer = _Interval.exact(0)
        elif self.method == "polynomial" and self.mesh == "uniform":
            answer = _Interval(*self.polynomial._integrate_boundary(
                self.epsilon, limit, count, bits, cells, *self._inserted))
        else:
            segments = [(a+j*(b-a)/count, a+(j+1)*(b-a)/count)
                        for a, b in base_segments for j in range(count)]
            if self.method == "polynomial":
                polynomial, power = self._inserted
                positive = self.polynomial.context.from_dict({p: c for p, c in polynomial.terms() if c > 0})
                negative = polynomial-positive
            answer = _Interval.exact(0)
            for marked in range(self.graph.ne):
                for cell in product(segments, repeat=dimension):
                    lower = [a for a, _ in cell]
                    upper = [b for _, b in cell]
                    volume = prod(b-a for a, b in cell)
                    lower.insert(marked, self.epsilon)
                    upper.insert(marked, self.epsilon)
                    if self.method == "polynomial":
                        density = self.polynomial._cell_bounds(positive, negative, _q(0), power,
                                                               lower, upper, bits)
                    else:
                        density = self.density_interval(lower, upper, marked=marked, bits=bits)
                    answer += volume*density
            answer *= self.epsilon
        if self.upper_cutoff is None:
            tail = self.tail_bound(limit)
            answer += _Interval(-tail, tail)
        return answer.lower, answer.upper

    def enclose(self, width, *, max_level=None, max_cells=None, bits=32):
        """Terminate at the specified width, absent an explicit resource limit.

        For an infinite upper cutoff the all-sector tail first fixes a finite
        cutoff.  Uniform refinement then concerns that fixed compact domain.
        Increasing the cutoff while using an expanding mesh is not used.
        """
        width = _rational(width)
        if width <= 0:
            raise ValueError("the enclosing width must be positive")
        bits = _integer(bits, "bits", 1)
        if max_level is not None:
            max_level = _integer(max_level, "max_level")
        limit = self.upper_cutoff
        tail = Fraction(0)
        if limit is None:
            constant = self.tail_bound(self.epsilon)
            quotient = 8*constant/width
            scale = max(1, (quotient.numerator+quotient.denominator-1)//quotient.denominator)
            limit = self.epsilon*scale**4
            tail = self.tail_bound(limit)
            if 2*tail > width/4:
                raise ArithmeticError("the complete infinite-tail width was not controlled")
        level = 0
        volume = self.epsilon*self.graph.ne*(limit-self.epsilon)**(self.graph.ne-1)
        volume_bits = max(0, volume.numerator.bit_length()-volume.denominator.bit_length()+1)
        while True:
            if max_level is not None and level > max_level:
                raise FourierBoundaryBudgetExceeded("requested width exceeds max_level")
            precision = bits+level+volume_bits
            lower, upper = self.interval(level, bits=precision, max_cells=max_cells,
                                         upper_cutoff=limit)
            if upper-lower <= width:
                return FourierBoundaryEnclosure(lower, upper, level, precision,
                                                self._cell_count(limit, level),
                                                self.epsilon, limit, tail,
                                                self.phase_power, self.method)
            level += 1


class _LocalFourierBoundary(ExactFourierBoundary):
    def _cofactor(self, lower, upper, marked):
        # Horizontality identifies every omitted-edge cofactor divided by
        # its signed time with the same scalar density.  Use a large time
        # to avoid cancellation on remote unbounded cells.  The actual
        # boundary face and its integration range are left untouched.
        omitted = max(range(self.graph.ne), key=lambda e: lower[e]+upper[e])
        return super()._cofactor(lower, upper, omitted)


class ExactLocalFourierKernel:
    """The original local T=1 kernel, as complete rational enclosures.

    At zero real momentum every inserted holomorphic current is homogeneous
    of degree zero, and the original density has degree minus the number
    of edges.  Its complete heat boundary at epsilon=1 and infinite upper
    cutoff is therefore its original projective local integral.  The
    Fourier phase is applied here: outputs are the real local kernel itself.

    ``interval(level)`` requests width ``2**(-level)`` and terminates with
    no mandatory budget.  With an explicit ``upper_cutoff``, ``level`` is
    instead the compact boundary's mesh refinement level; the exterior tail
    is still included.  ``enclose(width)`` returns the complete receipt.
    """

    def __init__(self, graph, sources, *, H, word=(), reason="original-circuit local fallback"):
        if graph.loops < 1 or graph.loops % 2:
            raise ValueError("the local Fourier fallback requires positive even loop number")
        self.boundary = _LocalFourierBoundary(
            graph, sources, [[0] for _ in range(graph.nv-1)],
            H=H, T=1, cutoffs=(1, None), word=word, method="circuit")
        self.original_graph = graph
        self.original_sources = self.boundary.sources
        self.original_word = self.boundary.word
        self.word = self.boundary.word
        self.H, self.T = self.boundary.H, 1
        self.reason = reason
        self.phase_power = 0
        self._phase = (-1)**(graph.loops//2)

    def _real_bounds(self, lower, upper):
        return (lower, upper) if self._phase == 1 else (-upper, -lower)

    def interval(self, level=0, *, bits=32, max_level=None, max_cells=None,
                 upper_cutoff=None):
        level = _integer(level, "local enclosure level")
        if upper_cutoff is None:
            result = self.enclose(Fraction(1, 1 << level), bits=bits,
                                  max_level=max_level, max_cells=max_cells)
            return result.lower, result.upper
        if max_level is not None and level > _integer(max_level, "max_level"):
            raise FourierBoundaryBudgetExceeded("requested refinement exceeds max_level")
        return self._real_bounds(*self.boundary.interval(
            level, bits=bits, max_cells=max_cells, upper_cutoff=upper_cutoff))

    def enclose(self, width, *, max_level=None, max_cells=None, bits=32):
        result = self.boundary.enclose(width, max_level=max_level,
                                       max_cells=max_cells, bits=bits)
        lower, upper = self._real_bounds(result.lower, result.upper)
        return FourierBoundaryEnclosure(
            lower, upper, result.level, result.bits, result.cells,
            result.epsilon, result.upper_cutoff, result.tail_bound, 0,
            "local-"+result.method)

    def terms(self, last, *, max_level=None, max_cells=None, bits=32):
        """Exact telescoping midpoints with complete rational remainder bounds."""
        last = _integer(last, "last local enclosure level")
        previous, running, used = Fraction(0), None, 0
        for level in range(last+1):
            result = self.enclose(Fraction(1, 1 << level), max_level=max_level,
                                  max_cells=max_cells, bits=bits)
            bounds = _Interval(result.lower, result.upper)
            running = bounds if running is None else running.intersect(bounds)
            value = (running.lower+running.upper)/2
            if result.upper_cutoff > result.epsilon:
                used += sum(self.boundary._cell_count(result.upper_cutoff, refinement)
                            for refinement in range(result.level+1))
            yield CubeSeriesTerm(level, value-previous, value,
                                 (running.upper-running.lower)/2,
                                 running.lower, running.upper, used)
            previous = value
