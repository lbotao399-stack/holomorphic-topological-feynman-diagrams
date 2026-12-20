"""Heat-edge bulk kernels at real external topological Fourier momenta."""

from fractions import Fraction
from itertools import combinations, product
from math import ceil, factorial, floor, isqrt, prod

from flint import fmpq_poly

from . import brute
from .bulk_kernels import _check_admissible, evaluate_bulk
from .forest_cubes import _Interval, _integer, _rational
from .linalg import basic_coefficient, det, shuffle_sign, wedge_all
from .topological_polynomial import (BulkPolynomial, BulkPolynomialBudgetExceeded,
                                     _q, rational, source_vectors)

__all__ = ["FourierBulkKernel", "ultraviolet_kernel"]


def ultraviolet_kernel(graph, sources, momenta, *, H, T, word=(), **options):
    """The local heat-edge limit at any balanced rational Fourier momenta."""
    source_vectors(graph, momenta, H=_integer(T, "topological dimension", 1))
    return evaluate_bulk(graph, sources, H=H, T=T, word=word, **options)


def _sqrt_bounds(x, bits):
    scale = 1 << bits
    lower = Fraction(isqrt((x.numerator * scale**2) // x.denominator), scale)
    if lower**2 == x:
        return _Interval.exact(lower)
    upper = lower + Fraction(1, scale)
    return _Interval(max(lower, x / upper), upper)


def _outward(lower, upper, bits):
    scale = 1 << bits
    return _Interval(Fraction(floor(lower * scale), scale),
                     Fraction(ceil(upper * scale), scale))


def _exp_minus(x, bits):
    """Rational bounds for exp(-x) at nonnegative x."""
    if not x:
        return _Interval.exact(1)
    if x >= bits:
        return _Interval(Fraction(), Fraction(1, 1 << bits))
    squares = 0
    while x > Fraction(1, 2):
        x /= 2
        squares += 1
    term = upper = Fraction(1)
    precision = bits + squares + 3
    target = Fraction(1, 1 << precision)
    j = 1
    while True:
        term *= x / j
        lower = upper - term
        if term <= target:
            interval = _outward(lower, upper, precision)
            for _ in range(squares):
                interval = _outward(interval.lower**2, interval.upper**2, precision)
            return interval
        term *= x / (j+1)
        upper = lower + term
        j += 2


class FourierBulkKernel(BulkPolynomial):
    """Positive-loop kernel on the finite faces min(t)=epsilon, max(t)<=L.

    momenta and sources use the graph's non-root or balanced full-vertex
    convention, in T real Fourier and H holomorphic coordinates respectively.
    interval() encloses the real coefficient of i**phase_power.
    """

    def __init__(self, graph, sources, momenta, *, H, T=1, max_terms=1_000_000,
                 max_total_terms=3_000_000, max_minors=100_000, check=True):
        H = _integer(H, "holomorphic dimension")
        T = _integer(T, "topological dimension", 1)
        hol = source_vectors(graph, sources, H=H)
        real = source_vectors(graph, momenta, H=T)
        if not graph.is_connected() or graph.loops < 1 or graph.ne != (H+T)*graph.loops+1:
            raise ValueError("a connected positive-loop tight bulk graph is required")
        _check_admissible(graph, H+T)
        self.phase_power = graph.loops*T % 4
        self.momenta = real
        # Build and check the two sets of currents in one Kirchhoff solve.
        super().__init__(graph, [p+h for p, h in zip(real, hol, strict=True)],
                         H=H+T, T=0, method="pfaffian", max_terms=max_terms,
                         max_total_terms=max_total_terms, max_minors=max_minors, check=check)
        self.H, self.T = H, T
        self.numeric_sources = hol
        self.sources = tuple(row[T:] for row in self.sources)
        self.mean_numerators = [row[:T] for row in self.current_numerators]
        self.current_numerators = [row[T:] for row in self.current_numerators]

    def _build_density(self):
        n, real = self.graph.loops, len(self.momenta[0])
        energy_square = self._sum(self.times[e] * self.current_numerators[e][i]**2
                                  for e in range(self.graph.ne) for i in range(real))
        self.energy_numerator, remainder = divmod(energy_square, self.U)
        if remainder:
            raise ArithmeticError("Fourier energy failed Kirchhoff division")
        # Factoring out i**(n*T) reverses the off-diagonal covariance sign.
        response = [[self._sum(self.cycles[r][e]*self.adjugate[r][s]*self.cycles[s][f]
                               for r in range(n) for s in range(n))
                     for f in range(self.graph.ne)] for e in range(self.graph.ne)]
        self._buffer(p for row in response for p in row)

        def wick(slots, component):
            if not slots:
                return self.context.constant(1)
            e, *others = slots
            singles = self.current_numerators[e][component] * wick(others, component)
            pairs = self._sum(response[e][f] * wick(others[:j] + others[j+1:], component)
                              for j, f in enumerate(others))
            return self._bounded(singles + self.U * pairs / 2)

        def count_minor():
            self.minors_used += 1
            if self.minors_used > self.max_minors:
                raise BulkPolynomialBudgetExceeded("Fourier density exceeds max_minors")

        def partition(remaining, component):
            if component == real:
                count_minor()
                if self.H-real == 1:
                    minor = int(det([[row[e] for e in remaining] for row in self.cycles]))
                    if not minor:
                        return self.context.constant(0)
                    return minor*self._product(self.current_numerators[e][real] for e in remaining)
                return self.determinant([[self.cycles[r][e] * self.current_numerators[e][i]
                                          for e in remaining]
                                         for i in range(real, self.H) for r in range(n)])
            total = self.context.constant(0)
            for chosen in combinations(range(len(remaining)), n):
                count_minor()
                slots = tuple(remaining[i] for i in chosen)
                minor = det([[row[e] for e in slots] for row in self.cycles])
                if minor:
                    factor = wick(slots, component)
                    if factor:
                        rest = tuple(e for i, e in enumerate(remaining) if i not in chosen)
                        total = self._bounded(total + int(minor)*shuffle_sign(chosen, len(remaining))
                                              * factor * partition(rest, component+1))
            return total

        last = self.graph.ne - 1
        raw = (-1)**last * partition(tuple(range(last)), 0)
        self.numerator, remainder = divmod(raw, self.times[last])
        if remainder:
            raise ArithmeticError("the Fourier form is not horizontal")
        self.power = n*self.H + (self.H-real) + Fraction(real, 2)
        while self.numerator and self.power >= 1:
            quotient, remainder = divmod(self.numerator, self.U)
            if remainder:
                break
            self.numerator = quotient
            self.power -= 1

    def check_at(self, times, sources=None):
        """Independent Gaussian forms at real multiples of the specified momenta."""
        values = [_rational(t) for t in times]
        if len(values) != self.graph.ne or min(values) <= 0:
            raise ValueError("one positive time is required on each edge")
        if sources is not None:
            raise ValueError("use the Fourier and holomorphic sources supplied at construction")
        t = tuple(map(_q, values))
        hol = brute.currents(self.graph, values, self.numeric_sources)
        u = rational(self.U(*t))
        real = brute.currents(self.graph, values, self.momenta)
        for numerators, currents in ((self.current_numerators, hol), (self.mean_numerators, real)):
            if any(rational(p(*t)) != u*current for row, expected in zip(numerators, currents)
                   for p, current in zip(row, expected)):
                raise ArithmeticError("original current differs from the grounded solve")
        hol_forms = brute.psi_forms(self.graph, values, hol, self.cycles)
        degree = self.graph.loops * self.T
        polynomial = fmpq_poly([])
        for s in range(degree+1):
            forms = []
            energy = Fraction()
            for i in range(self.T):
                form, contribution = brute.topological_form(self.graph, values, self.cycles,
                                                            [s*row[i] for row in self.momenta])
                energy += contribution
                forms.append(form)
            if energy*u != s*s*rational(self.energy_numerator(*t)):
                raise ArithmeticError("the Fourier energy differs from the grounded solve")
            value = basic_coefficient(wedge_all(forms + hol_forms), values)
            basis = fmpq_poly([_q(value)])
            for j in range(degree+1):
                if j != s:
                    basis *= fmpq_poly([-j, 1])/(s-j)
            polynomial += basis
        if any(polynomial[j] for j in range(1-degree%2, degree+1, 2)):
            raise ArithmeticError("Gaussian moment has incorrect parity")
        stripped = sum((-1)**((degree-j)//2)*rational(polynomial[j])
                       for j in range(degree%2, degree+1, 2))
        shift = self.power - self.H - Fraction(self.T, 2)
        if shift.denominator != 1 or stripped*u**int(shift) != rational(self.numerator(*t)):
            raise ArithmeticError("the polynomial differs from the Gaussian Fourier continuation")
        return True

    def _cell_bounds(self, positive, negative, offset, power, lo, hi, bits):
        # Monotonicity of U and of the electrical energy follows respectively
        # from the tree formula and minimization of sum(t_e * current_e**2).
        lower = tuple(map(_q, lo))
        upper = tuple(map(_q, hi))
        u0, u1 = rational(self.U(*lower)), rational(self.U(*upper))
        p0 = rational(self.energy_numerator(*lower))/u0
        p1 = rational(self.energy_numerator(*upper))/u1
        expo = _Interval(_exp_minus(p1, bits).lower, _exp_minus(p0, bits).upper)
        denominator = _Interval(u0, u1) ** int(power)
        if power.denominator == 2:
            denominator *= _Interval(_sqrt_bounds(u0, bits).lower, _sqrt_bounds(u1, bits).upper)
        lower = tuple(x-offset for x in lower)
        upper = tuple(x-offset for x in upper)
        value = _Interval(rational(positive(*lower) + negative(*upper)),
                          rational(positive(*upper) + negative(*lower)))
        result = value * expo / denominator
        return _outward(result.lower, result.upper, bits + 12)

    def interval(self, epsilon, L, *, word=(), subdivisions=1, bits=32, max_cells=100000):
        """Rational lower and upper integrals on the complete finite heat boundary."""
        epsilon, L = _rational(epsilon), _rational(L)
        if not 0 < epsilon <= L:
            raise ValueError("the cutoffs must satisfy 0 < epsilon <= L")
        count = _integer(subdivisions, "subdivisions", 1)
        bits = _integer(bits, "bits", 1)
        max_cells = _integer(max_cells, "max_cells", 1)
        return self._integrate_boundary(epsilon, L, count, bits, max_cells, *self.inserted(word))

    def _integrate_boundary(self, epsilon, L, count, bits, max_cells, polynomial, power):
        """Integrate a prepared word on the validated uniform grid."""
        if not polynomial or epsilon == L:
            return Fraction(), Fraction()
        m = self.graph.ne
        if m * count**(m-1) > max_cells:
            raise BulkPolynomialBudgetExceeded("the complete heat boundary exceeds max_cells")
        # A shift to the positive corner can capture cancellations on large
        # cells. Fall back to the original polynomial if expansion is costly.
        offset = _q(0)
        if prod(int(d)+1 for d in polynomial.degrees()) <= self.max_terms:
            offset = _q(epsilon)
            polynomial = polynomial.compose(*(x+offset for x in self.times))
        positive = self.context.from_dict({p: c for p, c in polynomial.terms() if c > 0})
        negative = polynomial - positive
        width = (L-epsilon)/count
        total = _Interval.exact(0)
        for marked in range(m):
            for cell in product(range(count), repeat=m-1):
                lower = [epsilon + j*width for j in cell]
                upper = [x+width for x in lower]
                lower.insert(marked, epsilon)
                upper.insert(marked, epsilon)
                total += self._cell_bounds(positive, negative, offset, power, lower, upper, bits)
        total *= epsilon * width**(m-1)
        return total.lower, total.upper

    def tail_bound(self, epsilon, L, *, word=()):
        """Absolute integral on min(t)=epsilon, max(t)>L, including all faces."""
        epsilon, L = _rational(epsilon), _rational(L)
        if not 0 < epsilon <= L:
            raise ValueError("the cutoffs must satisfy 0 < epsilon <= L")
        word = tuple(word)
        if not self.inserted(word)[0]:
            return Fraction()
        n, edges = self.graph.loops, self.graph.ne
        current_bounds = [sum(abs(row[i]) for row in self.numeric_sources)
                          for i in range(self.H)]
        sources = prod(bound**n for bound in current_bounds)
        insertions = prod(current_bounds[i] for _, i in word)
        partitions = factorial(edges-1) // factorial(n)**(self.H+self.T)
        # Number of partial Gaussian matchings on n labelled slots.
        previous, matchings = 1, 1
        for slots in range(2, n+1):
            previous, matchings = matchings, matchings + (slots-1)*previous
        gaussian = matchings**self.T * factorial((n*self.T+1)//2)
        # floor((L/epsilon)**(1/4)) is exact and at least one.
        root = isqrt(isqrt(L // epsilon))
        return (Fraction(factorial(edges) * partitions * gaussian * 4**(edges-1), root)
                * sources * insertions)
