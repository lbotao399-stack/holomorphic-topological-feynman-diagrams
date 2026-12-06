"""Integrate local positive resistances at fixed positive exterior data."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from math import ceil, comb, factorial, isqrt, prod
from operator import index

from flint import fmpq_mpoly_ctx

from response import rational
from htk.bulk_series import BulkSeriesTerm, BulkSeriesBudgetExceeded
from htk.forest_cube_expansion import _moment, _q


def specialize(polynomial, fixed):
    """None marks an integrated edge. The remaining entries are fixed resistances."""
    fixed = tuple(None if t is None else rational(t) for t in fixed)
    if any(t is not None and t <= 0 for t in fixed):
        raise ValueError("Fixed exterior resistances must be positive.")
    result = defaultdict(Fraction)
    for exponent, coefficient in polynomial.to_dict().items():
        if len(exponent) != len(fixed):
            raise ValueError("The time vector has the wrong size.")
        powers = tuple(int(p) for p, t in zip(exponent, fixed) if t is None)
        result[powers] += rational(coefficient) * prod(
            t ** int(p) for p, t in zip(exponent, fixed) if t is not None
        )
    return {a: c for a, c in result.items() if c}


def chart_powers(exponent, order, split):
    before = order[:split]
    after = order[split:]
    return tuple(
        sum(exponent[e] for e in before[: j + 1]) for j in range(len(before))
    ) + tuple(-sum(exponent[e] for e in after[j:]) for j in range(len(after)))


class PositiveFibre:
    """Complete Hepp sector expansion for products of graph and Dirichlet minors.

    Input dictionaries use nonnegative monomial exponents in original local-edge
    order. The integration is against ordinary dt for every supplied variable.
    Each denominator must have positive coefficients and a common minimal
    monomial on every sector. A missing chart or divergent face raises.
    """

    def __init__(self, numerator, denominators, *, max_sectors=50000, max_terms=200000):
        def entries(polynomial):
            return {
                tuple(map(index, a)): rational(c) for a, c in polynomial.items() if c
            }

        numerator = entries(numerator)
        denominators = [(entries(p), rational(q)) for p, q in denominators]
        if not denominators or any(
            not p or q <= 0 or q.denominator > 2 for p, q in denominators
        ):
            raise ValueError(
                "Use positive integer or half-integer powers of nonzero denominators."
            )
        self.dimension = len(next(iter(denominators[0][0])))
        m = self.dimension
        if m < 1:
            raise ValueError("At least one local resistance is required.")
        for polynomial in [numerator] + [p for p, _ in denominators]:
            if any(len(a) != m or any(index(k) < 0 for k in a) for a in polynomial):
                raise ValueError(
                    "Local exponents must be nonnegative and have the same dimension."
                )
        if any(any(c <= 0 for c in p.values()) for p, _ in denominators):
            raise ValueError(
                "Positive-coefficient Kirchhoff or Dirichlet polynomials are required."
            )
        self.max_terms = index(max_terms)
        self.context = fmpq_mpoly_ctx.get(tuple(f"r{j}" for j in range(m)))
        self.components = []
        self.total_power = sum(q for _, q in denominators)
        self.sectors = factorial(m + 1) if numerator else 0
        if self.sectors > max_sectors:
            raise BulkSeriesBudgetExceeded(
                "The complete set of local order sectors exceeds the budget."
            )
        if not numerator:
            return
        for order in permutations(range(m)):
            for split in range(m + 1):
                offset = [Fraction(0)] * m
                factors, scale, ratio = [], Fraction(1), Fraction(0)
                for polynomial, q in denominators:
                    mapped = {
                        chart_powers(a, order, split): rational(c)
                        for a, c in polynomial.items()
                    }
                    base = tuple(map(min, zip(*mapped)))
                    if base not in mapped:
                        raise ValueError(
                            "The positive denominator lacks a common minimal monomial."
                        )
                    constant, total = mapped[base], sum(mapped.values())
                    # A rational square centre at or above the midpoint gives |1-V/M| < 1.
                    middle = 256**2 * (constant + total) / 2
                    integer = isqrt(ceil(middle))
                    if integer**2 < middle:
                        integer += 1
                    root = Fraction(integer, 256)
                    centre = root**2
                    scale /= root ** int(2 * q)
                    ratio = max(
                        ratio, abs(1 - constant / centre), abs(1 - total / centre)
                    )
                    exps = {
                        tuple(2 * (x - y) for x, y in zip(a, base)): _q(c / centre)
                        for a, c in mapped.items()
                    }
                    factors.append(
                        (self.context.constant(1) - self.context.from_dict(exps), q)
                    )
                    offset = [old + q * k for old, k in zip(offset, base)]
                if ratio >= 1:
                    raise ArithmeticError(
                        "The complete local sector needs a strictly convergent expansion."
                    )
                rows = {}
                for a, c in numerator.items():
                    if not c:
                        continue
                    powers = chart_powers(tuple(k + 1 for k in a), order, split)
                    final = tuple(
                        2 * (k - shift) - 1 for k, shift in zip(powers, offset)
                    )
                    if any(k < 0 or k.denominator != 1 for k in final):
                        raise ValueError(
                            "The complete local integrand has a nonintegrable boundary power."
                        )
                    rows[tuple(map(int, final))] = _q(rational(c) * 2**m)
                chart = self.context.from_dict(rows)
                self.components.append(
                    (chart, factors, scale, ratio, _moment(chart, absolute=True))
                )

    def bounded(self, polynomial):
        if len(polynomial) > self.max_terms:
            raise BulkSeriesBudgetExceeded(
                "A complete local moment polynomial exceeds max_terms."
            )
        return polynomial

    def enclosure(self, order):
        order = index(order)
        if order < 0:
            raise ValueError("A nonnegative series order is required.")
        partial = term = error = Fraction(0)
        for chart, factors, scale, ratio, mass in self.components:
            if not chart:
                continue
            # Truncated product of the binomial series, grouped by total order.
            expansion = [self.context.constant(1)]
            for factor, q in factors:
                powers = [self.context.constant(1)]
                for j in range(1, order + 1):
                    powers.append(
                        self.bounded(powers[-1] * factor) * _q((q + j - 1) / j)
                    )
                expansion = [
                    self.bounded(
                        sum(
                            (
                                self.bounded(expansion[i] * powers[k - i])
                                for i in range(min(k + 1, len(expansion)))
                            ),
                            self.context.constant(0),
                        )
                    )
                    for k in range(order + 1)
                ]
            moments = [scale * _moment(self.bounded(chart * p)) for p in expansion]
            partial += sum(moments)
            term += moments[-1]
            n = ceil(self.total_power)
            tail = ratio ** (order + 1) * sum(
                Fraction(comb(order + j, j)) / (1 - ratio) ** (n - j) for j in range(n)
            )
            error += scale * mass * tail
        return BulkSeriesTerm(order, term, partial, error)
