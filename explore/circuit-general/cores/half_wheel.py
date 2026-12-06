"""Projective wheel integrals with integral edge powers and half-integral q.

Spoke i ends at rim vertex i. Rim edge i joins i to i+1 cyclically.
The output maps powers of pi to rational coefficients, in the same
Schwinger normalization as wheel.integrate and halfq.wheel_value.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod

from halfq import gamma
from wheel import pmul, ppow, pshift


@lru_cache(maxsize=256)
def _spoke_factor(twice_q, power):
    return gamma(Fraction(twice_q, 2) - power)[0]


def indices(spoke, rim, q):
    """Return counts on the doubled node grid and the rational gamma factor."""
    if isinstance(q, (bool, float, complex)):
        raise TypeError("the pole order must be exact")
    q = Fraction(q)
    n = len(spoke)
    if q.denominator != 2 or len(rim) != n or n < 4 or n % 2:
        raise ValueError("integral powers at a half-integer pole require an even wheel")
    powers = (*spoke, *rim)
    if any(type(p) is not int for p in powers):
        raise TypeError("Schwinger powers must be integers")
    twice_q = q.numerator
    if 2 * sum(powers) != n * twice_q:
        raise ValueError("wheel powers must sum to n*q")
    if min(powers) < 1 or 2 * max(powers) >= twice_q or 2 * sum(rim) <= twice_q:
        raise ValueError("divergent wheel edge or rim cycle")

    nodes = Counter()
    center = 0
    for i, power in enumerate(rim):
        center += 2 * spoke[i] + rim[i-1] + power - twice_q
        nodes.update(range(center - power + 1, center + power, 2))
    left, right = min(nodes), max(nodes)
    if right - left >= twice_q - 2:
        raise ValueError("divergent wheel interval at the hub")
    counts = tuple(nodes[j] for j in range(left, right + 1))
    factor = prod(_spoke_factor(twice_q, p) * factorial(r-1) for p, r in zip(spoke, rim))
    return min(counts, counts[::-1]), factor


@lru_cache(maxsize=64)
def _multiplicity(twice_q):
    poly = (Fraction(0), Fraction(2))
    for j in range(1, twice_q-2, 2):
        poly = pmul(poly, (Fraction(-j*j, 4), 0, 1))
    return tuple(c / factorial(twice_q-2) for c in poly)


@lru_cache(maxsize=1024)
def _shifted_multiplicity(twice_q, shift):
    return pshift(_multiplicity(twice_q), shift)


def _principal_parts(counts):
    """Partial fractions of the inverse product of the occupied linear factors."""
    occupied = [(Fraction(j, 2), m) for j, m in enumerate(counts) if m]
    for node, order in occupied:
        other = (Fraction(1),)
        for j, m in occupied:
            if j != node:
                other = pmul(other, ppow((node-j, 1), m))
        inverse = []
        for k in range(order):
            convolution = sum(other[t] * inverse[k-t] for t in range(1, min(k+1, len(other))))
            inverse.append((int(k == 0) - convolution) / other[0])
            yield node, order-k, inverse[k]


@lru_cache(maxsize=None)
def _bernoulli(k):
    if k == 0:
        return Fraction(1)
    return -sum(comb(k+1, j) * _bernoulli(j) for j in range(k)) / (k+1)


@lru_cache(maxsize=2048)
def _endpoint(twice_start, weight):
    """Finite initial part of the integer or half-integer reciprocal-power series."""
    return sum((Fraction(2, k)**weight for k in range(1 if twice_start % 2 else 2,
                                                       twice_start, 2)), Fraction())


@lru_cache(maxsize=8192)
def _period(twice_q, counts):
    """Rational coefficients after removing the gamma factor and pi**(n/2)."""
    total = sum(counts)
    parts = list(_principal_parts(counts))
    radial = Counter()
    for j, k, x in parts:
        for l, t, y in parts:
            radial[j-l, k+t-1] += (-1)**(total+t) * comb(k+t-2, k-1) * x * y

    series = Counter()
    rational = Fraction()
    for (shift, order), value in radial.items():
        if not value:
            continue
        multiplicity = _shifted_multiplicity(twice_q, shift)
        twice_start = twice_q - 2 - int(2 * shift)
        for k, coefficient in enumerate(multiplicity[:order]):
            weight = order - k
            pole = value * coefficient
            rational -= pole * _endpoint(twice_start, weight)
            series[twice_start % 2, weight] += pole

    result = Counter({0: rational})
    for (half_grid, weight), coefficient in series.items():
        if not coefficient:
            continue
        if weight % 2:
            raise ArithmeticError("odd pole residues failed to cancel within one lattice")
        # Euler's zeta(2k) evaluation on each of the two unit lattices.
        euler = (-1)**(weight//2 + 1) * 2**(weight-1) * _bernoulli(weight) / factorial(weight)
        result[weight] += coefficient * euler * (2**weight - 1 if half_grid else 1)
    return tuple((w, c) for w, c in sorted(result.items()) if c)


def integrate(spoke, rim, q):
    counts, factor = indices(spoke, rim, q)
    return {len(spoke)//2 + w: factor * c for w, c in _period(Fraction(q).numerator, counts)}


def integrate_polynomial(order, coefficients, q):
    """Collect whole radial integrands before evaluating their two lattices."""
    spokes, rims = order
    n = len(spokes)
    permutations = []
    for start in range(n):
        for step in (1, -1):
            cycle = [(start + step*i) % n for i in range(n)]
            permutations.append(tuple(spokes[i] for i in cycle)
                                + tuple(rims[i if step == 1 else (i-1) % n] for i in cycle))
    orbits = Counter()
    for powers, coefficient in coefficients:
        key = min(tuple(powers[i] for i in permutation) for permutation in permutations)
        orbits[key] += Fraction(coefficient)
    groups = Counter()
    for powers, coefficient in orbits.items():
        counts, factor = indices(powers[:n], powers[n:], q)
        groups[counts] += coefficient * factor
    result = Counter()
    used = 0
    for counts, coefficient in groups.items():
        if coefficient:
            used += 1
            for w, c in _period(Fraction(q).numerator, counts):
                result[n//2 + w] += coefficient * c
    return {k: v for k, v in result.items() if v}, sum(bool(c) for c in orbits.values()), used
