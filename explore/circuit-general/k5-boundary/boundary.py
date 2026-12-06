"""Dimensionally regulated reduction of the nine K5 distances to planar propagators."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import comb, factorial, prod
from operator import index
from pathlib import Path
import re
import sys

import networkx as nx
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "k5-uniform"))
from k5_dimension import E5, complete_momentum

sys.path.insert(0, str(HERE.parents[1] / "nonSP/verify/prism_forcer"))
from periods import PRISM, edge_order, form, read_vectors, tagged
from shift import EP, FIELD, dimension_shift, laurent, propagators, vector


def edge(u, v):
    return E5.index(tuple(sorted((u, v))))


@cache
def dual_routings(missing):
    """Dual of the triangular bipyramid, with the original 01 edge cut at Q^2=1."""
    apices = E5[missing]
    rim = tuple(v for v in range(5) if v not in apices)
    faces = [(u, i) for u in apices for i in range(3)]
    sides = {}
    for u, i in faces:
        sides[frozenset(((u, i), (u, (i-1) % 3)))] = edge(u, rim[i])
    for i in range(3):
        sides[frozenset(((apices[0], i), (apices[1], i)))] = edge(rim[i], rim[(i+1) % 3])
    if set(sides.values()) != set(range(10)) - {missing}:
        raise ArithmeticError("The planar dual lost an original distance.")
    dual = nx.Graph()
    dual.add_edges_from(tuple(pair) for pair in sides)
    routings = []
    for mapping in nx.isomorphism.GraphMatcher(nx.Graph(PRISM), dual).isomorphisms_iter():
        order = tuple(sides[frozenset((mapping[u], mapping[v]))] for u, v in PRISM)
        cut = order.index(edge(0, 1))
        if cut in (0, 1):  # representatives of the rung and triangle-edge orbits
            routings.append((cut, tuple(order[i] for i in edge_order(cut)[1:])))
    if not routings:
        raise ArithmeticError("No permitted prism routing for the marked unit edge.")
    return routings


def planar_key(weights):
    missing = weights.index(0)
    return min((cut, tuple(weights[i] for i in ordered)) for cut, ordered in dual_routings(missing))


def star_indices(alpha, q, pair):
    q, alpha = index(q), tuple(map(index, alpha))
    complete_momentum(alpha, q)
    x, y = pair
    if x == y or {x, y} - {2, 3, 4}:
        raise ValueError("Select two different integrated vertices from 2, 3, 4.")
    xy = edge(x, y)
    adjacent = tuple((edge(x, j), edge(y, j)) for j in range(5) if j not in (x, y))
    return tuple(q-a for a in alpha), xy, adjacent


def boundary_terms(alpha, q, pair=(2, 3)):
    """Complete meromorphic identity in d=2q-2ep; original labels 0,1 are fixed."""
    beta, xy, adjacent = star_indices(alpha, q, pair)
    frontier = {beta: FIELD.one}
    leaves = defaultdict(lambda: FIELD.zero)
    count = 0
    while frontier:
        following = defaultdict(lambda: FIELD.zero)
        for weights, coefficient in frontier.items():
            if not coefficient:
                continue
            if 0 in weights:
                leaves[planar_key(weights)] += coefficient
                continue
            count += 1
            degree = 2*weights[xy] + sum(weights[i] for i, _ in adjacent)
            factor = coefficient / FIELD([-2, 2*q-degree])
            for i, j in adjacent:
                for lower, sign in ((xy, 1), (j, -1)):
                    shifted = list(weights)
                    shifted[i] += 1
                    shifted[lower] -= 1
                    following[tuple(shifted)] += FIELD(sign*weights[i])*factor
        frontier = following
    return {k: v for k, v in sorted(leaves.items()) if v}, count


def closed_boundary(alpha, q, pair=(2, 3)):
    """Sum all IBP paths by their first deleted edge. Each factor has simple poles."""
    beta, xy, adjacent = star_indices(alpha, q, pair)
    central = beta[xy]
    outer = tuple(beta[j] for _, j in adjacent)
    degree = 2*central + sum(beta[i] for i, _ in adjacent)
    denominators = {}
    leaves = defaultdict(lambda: FIELD.zero)
    for deleted in range(4):  # 0 = xy, 1..3 = the three yj
        right_ranges = [(c,) if deleted == k+1 else range(c) for k, c in enumerate(outer)]
        for right in product(*right_ranges):
            r = sum(right)
            for left_total in ((central,) if deleted == 0 else range(central)):
                l = left_total
                low, high = (-r, l-1) if deleted == 0 else (1-r, l)
                if (low, high) not in denominators:
                    denominators[low, high] = prod(
                        (FIELD([-2, 2*q-degree+h]) for h in range(low, high+1)), start=FIELD.one)
                ways_right = factorial(r) // prod(map(factorial, right))
                if deleted:
                    ways_right = ways_right*right[deleted-1] // r
                paths = (-1)**r * ways_right * comb(l+r-1, l-1 if deleted == 0 else l)
                for l0 in range(l+1):
                    for l1 in range(l-l0+1):
                        left = (l0, l1, l-l0-l1)
                        coefficient = paths * (factorial(l) // prod(map(factorial, left)))
                        weights = list(beta)
                        weights[xy] -= l
                        for (i, j), lc, rc in zip(adjacent, left, right):
                            weights[i] += lc+rc
                            weights[j] -= rc
                            coefficient *= factorial(weights[i]-1) // factorial(beta[i]-1)
                        key = planar_key(weights)
                        leaves[key] += FIELD(coefficient) / denominators[low, high]
    return {k: v for k, v in sorted(leaves.items()) if v}


def valuation(polynomial):
    return next(j for j, value in enumerate(reversed(polynomial.to_list())) if value)


def signed_order(coefficient):
    return valuation(coefficient.numer()) - valuation(coefficient.denom())


class PeriodCalculation:
    """Combine regulated boundary terms before expanding in the dimension."""

    def __init__(self, directory, executable):
        self.directory, self.executable = Path(directory), Path(executable).resolve(strict=True)
        self.rows, self.transfers, self.series = {}, {}, {}

    def reduce_new_leaves(self, keys):
        for cut in (0, 1):
            missing = sorted(k for k in keys if k[0] == cut and k not in self.rows)
            for start in range(0, len(missing), 96):
                batch = missing[start:start+96]
                jobs = tagged((j, propagators(powers)) for j, (_, powers) in enumerate(batch))
                result = read_vectors(form(self.directory, self.executable, "boundary", jobs, cut))
                for j, key in enumerate(batch):
                    # A first deletion leaves all eight propagators at positive
                    # powers. Losing its tag would discard a boundary integral.
                    if j not in result:
                        raise ArithmeticError(f"Missing or zero FORM reduction for {key}.")
                    self.rows[key] = result[j]

    def master_coordinates(self, terms, q):
        if q not in self.transfers:
            self.transfers[q] = dimension_shift(self.directory, self.executable, q-2, PRISM)
        ordinary, transfer = self.transfers[q]
        self.reduce_new_leaves(terms)
        combined = [FIELD.zero for _ in ordinary]
        for key, coefficient in terms.items():
            reduced = vector(self.rows[key], q-2, PRISM)
            for i, value in enumerate(reduced):
                combined[i] += coefficient*value
        result = [sum((c*row[j] for c, row in zip(combined, transfer)), FIELD.zero)
                  for j in range(len(ordinary))]
        return ordinary, result

    def laurent_parts(self, ordinary, coordinates):
        """All poles of each ordinary three-loop basis integral are at most triple."""
        contributions = []
        for j, (integral, coefficient) in enumerate(zip(ordinary, coordinates)):
            part = defaultdict(lambda: sp.S.Zero)
            contributions.append(part)
            if not coefficient or signed_order(coefficient) > 3:
                continue
            needed = -signed_order(coefficient)
            if needed+3 > 9:
                raise ArithmeticError("Requested order exceeds FORCER's msbarexpand=9 interface.")
            key = (j, needed)
            if key not in self.series:
                # The FORCER table uses a finite expansion order and includes
                # explicit alarms beyond its known coefficients. Reject either
                # an unresolved master or a dropped requested coefficient.
                expression = form(self.directory, self.executable, f"ordinary{j}", integral,
                                  option=f"msbarexpand={max(0, needed+3)},keepzeta2")
                source = "".join(expression.split()).replace("\\", "")
                if not re.fullmatch(r"(?:ep|z[0-9]+|[0-9+*/^-])+", source):
                    raise ArithmeticError("The master expansion contains an unresolved coefficient.")
                expanded = sp.sympify(source.replace("^", "**"), locals={"ep": EP}).expand()
                if not (expanded*EP**3).expand().is_polynomial(EP):
                    raise ArithmeticError("Unexpected pole structure in the ordinary basis.")
                self.series[key] = {k: expanded.coeff(EP, k) for k in range(-3, needed+1)}
            for a, c in laurent(coefficient, 3).items():
                for b, value in self.series[key].items():
                    if a+b <= 0:
                        part[a+b] += sp.Rational(c)*value
        return [{k: sp.expand(v) for k, v in part.items()} for part in contributions]

    def finite_part(self, ordinary, coordinates):
        parts = self.laurent_parts(ordinary, coordinates)
        coefficients = {k: sum(part.get(k, 0) for part in parts)
                        for k in {k for part in parts for k in part}}
        if any(value for k, value in coefficients.items() if k < 0):
            raise ArithmeticError(f"A pole survives in the complete convergent period: {coefficients}")
        return coefficients.get(0, sp.S.Zero)

    def evaluate(self, alpha, q, pair=(2, 3)):
        terms, count = boundary_terms(alpha, q, pair)
        ordinary, coordinates = self.master_coordinates(terms, q)
        value = self.finite_part(ordinary, coordinates)
        normalization = sp.Rational(prod(factorial(q-a-1) for a in alpha), factorial(q-1))
        return sp.expand(normalization*value), terms, count, coordinates
