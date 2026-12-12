"""Complete original-current cubes in every holomorphic dimension.

This is the dimension-independent version of the dominant-tree atlas.  No
expanded current polynomial, scalar period, or automatic size limit is used.
The complete rational interval sequence converges on the closed unit cubes.
Only an explicitly supplied cell/level limit can stop an enclosure request.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod

from . import brute
from .forest_cubes import (ForestCubes, GreedyCube, CubeSeriesTerm, _Interval,
                           _det_interval, _integer, _permutation_at, _rational, _tree)
from .graph import Graph
from .linalg import det, perm_sign
from .topological_polynomial import source_vectors
from .treeflow import tree_flow


class HolomorphicCubeBudgetExceeded(RuntimeError):
    """An explicit complete-atlas resource limit was reached."""


class HolomorphicCubes(ForestCubes):
    """All original sources, all spanning trees, and all ordered cotrees.

    ``H`` is any positive integer.  Admissibility is checked independently
    by the unified entry point; this atlas requires a connected bridgeless
    graph with ``edges-1=H*loops``.  All finite original current words are
    supported, including repeated entries.  The tree scan uses cotrees of
    size ``loops`` and therefore has no dimension-dependent subset budget.
    """

    def __init__(self, graph, sources, *, H, check=1):
        self.G = self.graph = Graph(graph.nv, graph.edges, graph.name)
        self.H = _integer(H, "holomorphic dimension", 1)
        self.loops = self.G.loops
        if not self.G.is_connected() or self.loops < 1 or self.G.ne != self.H*self.loops+1:
            raise ValueError("a connected positive-loop tight holomorphic graph is required")
        self.sources = tuple(map(tuple, source_vectors(self.G, sources, H=self.H)))
        self.dimension = self.G.ne-1
        self.check = _integer(check, "check count")
        self._checked = set()
        self.max_det_states = 512
        self.tree_count = int(brute.symanzik_U(self.G, [1]*self.G.ne))
        self.orders_per_tree = factorial(self.loops)
        self.chart_count = self.tree_count*self.orders_per_tree
        trees, flows = [], []
        for cotree in combinations(range(self.G.ne), self.loops):
            omitted = set(cotree)
            selected = tuple(e for e in range(self.G.ne) if e not in omitted)
            if _tree(self.G, selected):
                trees.append(selected)
                flows.append(tuple(value for row in tree_flow(self.G, self.sources, selected) for value in row))
        if len(trees) != self.tree_count:
            raise ArithmeticError("the independent determinant tree count differs")
        if any(all(edge in tree for tree in trees) for edge in range(self.G.ne)):
            raise ValueError("the positive-loop cube atlas requires a bridgeless graph")
        order = sorted(range(len(trees)), key=lambda j: trees[j])
        self.trees = tuple(trees[j] for j in order)
        self._flows = tuple(flows[j] for j in order)
        self.stats = {"loops": self.loops, "holomorphic_dimension": self.H,
                      "dimension": self.dimension, "spanning_trees": self.tree_count,
                      "complete_cubes": self.chart_count,
                      "global_current_numerator_constructed": False,
                      "all_original_sources_retained": True}

    def chart(self, position):
        position = _integer(position, "chart position")
        if position >= self.chart_count:
            raise IndexError("chart position is outside the complete atlas")
        tree_position, order_position = divmod(position, self.orders_per_tree)
        tree = self.trees[tree_position]
        cotree = tuple(e for e in range(self.G.ne) if e not in tree)
        cube = HolomorphicCube(self, position, tree_position, _permutation_at(cotree, order_position))
        if position < self.check and position not in self._checked:
            cube.check_original()
            self._checked.add(position)
        return cube

    def series(self, word=(), *, reason="complete original-current cube integral"):
        word = tuple((_integer(e, "original edge"), _integer(a, "holomorphic index")) for e, a in word)
        if any(e >= self.G.ne or a >= self.H for e, a in word):
            raise ValueError("an original current slot lies outside the graph")
        return ExactHolomorphicCubeSeries(self, word, reason)


class HolomorphicCube(GreedyCube):
    """The complete positive-tree cube, with the original orientation."""

    def __init__(self, atlas, position, tree_position, cotree_order):
        super().__init__(atlas, position, tree_position, cotree_order)
        natural = tuple(e for e in range(atlas.G.ne) if e not in self.tree)
        permutation = [natural.index(e) for e in cotree_order]
        self.sign = self.orientation * (-1)**(atlas.H*atlas.loops + comb(atlas.H, 2)*comb(atlas.loops, 2))
        self.sign *= (atlas.G.sigma(self.tree)*perm_sign(permutation))**atlas.H

    def _currents(self, coordinates, derivative=True):
        zero = coordinates[0]*0
        denominator = zero
        numerator = [zero]*(self.atlas.H*self.atlas.G.ne)
        derivative_denominator = [zero]*self.dimension
        derivative_numerator = [[zero]*self.dimension for _ in numerator]
        for exponent, flow in zip(self.weight_exponents, self.atlas._flows):
            factors = [value**power for value, power in zip(coordinates, exponent)]
            weight = prod(factors)
            denominator += weight
            for entry, value in enumerate(flow):
                if value:
                    numerator[entry] += value*weight
            if derivative:
                for direction, power in enumerate(exponent):
                    if not power:
                        continue
                    change = power*coordinates[direction]**(power-1)
                    change *= prod(value for j, value in enumerate(factors) if j != direction)
                    derivative_denominator[direction] += change
                    for entry, value in enumerate(flow):
                        if value:
                            derivative_numerator[entry][direction] += value*change
        values = tuple(value/denominator for value in numerator)
        if not derivative:
            return denominator, values, ()
        jacobian = tuple(tuple((entry-value*change)/denominator for entry, change in zip(row, derivative_denominator))
                         for row, value in zip(derivative_numerator, values))
        return denominator, values, jacobian

    def currents(self, point):
        denominator, values, unused = self._currents(self._point(point), derivative=False)
        if denominator < 1:
            raise ArithmeticError("the normalized Kirchhoff denominator is below one")
        return tuple(tuple(values[self.atlas.H*e:self.atlas.H*(e+1)]) for e in range(self.atlas.G.ne))

    def current_jacobian(self, point):
        unused, values, jacobian = self._currents(self._point(point))
        return tuple(tuple(jacobian[self.atlas.H*e+a] for a in range(self.atlas.H))
                     for e in range(self.atlas.G.ne))

    def density(self, point, word=()):
        unused, values, jacobian = self._currents(self._point(point))
        matrix = tuple(jacobian[self.atlas.H*e+a] for e in self.cotree_order for a in range(self.atlas.H))
        return self.sign*det(matrix)*prod(values[self.atlas.H*e+a] for e, a in word)

    def _cell(self, bounds, word):
        centre = tuple((a+b)/2 for a, b in bounds)
        unused, centre_currents, centre_jacobian = self._currents(centre)
        centre_matrix = tuple(centre_jacobian[self.atlas.H*e+a]
                              for e in self.cotree_order for a in range(self.atlas.H))
        centre_determinant = det(centre_matrix)
        value = self.sign*centre_determinant*prod(centre_currents[self.atlas.H*e+a] for e, a in word)
        denominator, currents, jacobian = self._currents(tuple(_Interval(a, b) for a, b in bounds))
        if denominator.lower < 1:
            raise ArithmeticError("the complete cube interval lost the constant-one denominator")
        matrix = tuple(jacobian[self.atlas.H*e+a] for e in self.cotree_order for a in range(self.atlas.H))
        determinant = _det_interval(matrix, centre_matrix, centre_determinant, self.atlas.max_det_states)
        enclosure = self.sign*determinant*prod((currents[self.atlas.H*e+a] for e, a in word),
                                              start=_Interval.exact(1))
        if not enclosure.lower <= value <= enclosure.upper:
            raise ArithmeticError("the exact original midpoint escaped its complete interval")
        return value, enclosure


class ExactHolomorphicCubeSeries:
    """Convergent rational series for the entire original holomorphic kernel."""

    def __init__(self, atlas, word, reason):
        self.atlas, self.word, self.reason = atlas, word, reason
        self.original_graph = atlas.G
        self.original_sources = atlas.sources
        self.original_word = word
        self.phase_power = 0

    def _level(self, level, max_cells=None):
        level = _integer(level, "refinement level")
        count = 1 << level
        cells = self.atlas.chart_count*count**self.atlas.dimension
        if max_cells is not None and cells > _integer(max_cells, "max_cells", 1):
            raise HolomorphicCubeBudgetExceeded("the complete atlas level exceeds max_cells")
        volume = Fraction(1, count**self.atlas.dimension)
        partial, enclosure = Fraction(0), _Interval.exact(0)
        for cube in self.atlas.charts():
            for cell in product(range(count), repeat=self.atlas.dimension):
                bounds = tuple((Fraction(j, count), Fraction(j+1, count)) for j in cell)
                value, interval = cube._cell(bounds, self.word)
                partial += volume*value
                enclosure += volume*interval
        return partial, enclosure, cells

    def terms(self, last, *, max_cells=None):
        last = _integer(last, "last level")
        previous, running, used = Fraction(0), None, 0
        for level in range(last+1):
            value, interval, cells = self._level(level, max_cells)
            running = interval if running is None else running.intersect(interval)
            used += cells
            error = max(abs(value-running.lower), abs(running.upper-value))
            yield CubeSeriesTerm(level, value-previous, value, error, running.lower, running.upper, used)
            previous = value

    def interval(self, level=0, *, max_cells=None):
        unused, interval, unused_cells = self._level(level, max_cells)
        return interval.lower, interval.upper

    def enclose(self, width, *, max_cells=None, max_level=None):
        width = _rational(width)
        if width <= 0:
            raise ValueError("the enclosing width must be positive")
        max_level = None if max_level is None else _integer(max_level, "max_level")
        previous, running, used, level = Fraction(0), None, 0, 0
        while True:
            if max_level is not None and level > max_level:
                raise HolomorphicCubeBudgetExceeded("the requested width exceeds max_level")
            value, interval, cells = self._level(level, max_cells)
            running = interval if running is None else running.intersect(interval)
            used += cells
            error = max(abs(value-running.lower), abs(running.upper-value))
            if running.upper-running.lower <= width:
                return CubeSeriesTerm(level, value-previous, value, error, running.lower, running.upper, used)
            previous, level = value, level+1
