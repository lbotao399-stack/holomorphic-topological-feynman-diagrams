"""All-loop local kernel as a signed sum of rational G-functions.

Prevalidated inputs from subject/evaluator/evaluate.py. No period lookup,
singular interpolation, recursion on graphs, or empirical precision target.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod

from . import brute
from .bulk_series import BulkSeriesBudgetExceeded, BulkSeriesTerm
from .g_period import GPeriod, _integer
from .graph import Graph
from .linalg import det, inverse, matmul, shuffle_sign, transpose
from .series import series_chains


def _cancellation(graph, T):
    # T=1 loses one power of U at every even loop order. When H=0
    # there are only n/2 Pfaffian denominators before simplification.
    if not T:
        return 0
    return graph.loops // 2 if graph.nv == 2 else 1


def _grid_size(chains, edges, degree, cap):
    """Number of Newton samples in the chart t_last=1."""
    counts = [1]
    for chain in chains:
        size = chain.length - int(edges - 1 in chain.edges)
        if not size:
            continue
        grow = [comb(i + size - 1, i) for i in range(min(cap, degree) + 1)]
        nxt = [0] * min(degree + 1, len(counts) + len(grow) - 1)
        for j, c in enumerate(counts):
            for i, d in enumerate(grow[: len(nxt) - j]):
                nxt[i + j] += c * d
        counts = nxt
    return sum(counts)


def cost_bound(graph, T, word_size, level=None):
    n, edges = graph.loops, graph.ne
    cancel = _cancellation(graph, T)
    degree = n * n - 1 - n * T // 2 + n * (word_size - cancel)
    partition = series_chains(graph)
    chains = len(partition)
    cap = n + word_size - cancel - 1
    samples = _grid_size(partition, edges, degree, cap)
    orders = factorial(chains - 1)
    periods = min((n + word_size - cancel) ** chains, comb(chains + degree - 1, degree))
    out = {
        "numerator_degree": degree,
        "chain_degree_max": cap,
        "removed_kirchhoff_powers": cancel,
        "samples": samples,
        "minor_determinants_per_sample": 2 * comb(edges - 1, n) if T else 1,
        "differences_per_sample": 2**degree,
        "periods": periods,
        "core_edges": chains,
        "orders_per_period": orders,
        "filtration": max(0, chains - 2),
    }
    if level is not None:
        level = _integer(level, "level")
        if level < 0:
            raise ValueError("negative level")
        out.update(
            series_cells=samples + (level + 1) * orders * periods,
            terms_per_sector_polynomial=(n * level + 1) ** max(0, chains - 2),
        )
    return out


def _wick(edges, covariance):
    """Pair the distinct edge slots of one topological minor."""
    cache = {(): F(1)}
    for size in range(2, len(edges) + 1, 2):
        for group in combinations(edges, size):
            cache[group] = sum(
                covariance[group[0]][group[j]] * cache[group[1:j] + group[j + 1 :]]
                for j in range(1, size)
            )
    return cache[edges]


def _sample(g, times, lam, topological, word, C):
    """Polynomial coefficient after the guaranteed Kirchhoff cancellation."""
    n, N = len(C), g.ne
    currents = brute.currents(g, times, lam)
    u = brute.symanzik_U(g, times, C)
    h = len(currents[0])
    # Require exactly the differential components avoiding the last edge.
    # The Pfaffian has degree n independent of the number of holomorphic rows.
    columns = range(N - 1)
    hol = [[row[e] * currents[e][i] for e in columns] for i in range(h) for row in C]
    if topological:
        im = inverse(brute.period_matrix(g, times, C))
        cov = matmul(transpose(C), matmul(im, C))
        coefficient = F(0)
        for first in combinations(columns, n):
            top = det([[row[e] for e in first] for row in C])
            if not top:
                continue
            keep = [e for e in columns if e not in first]
            minor = det([[row[e] for e in keep] for row in hol])
            if minor:
                coefficient += (
                    shuffle_sign(first, N - 1) * top * minor * _wick(first, cov)
                )
        coefficient *= F(-1, 2) ** (n // 2)
    else:
        coefficient = det(hol)
    return (
        ((-1) ** (N - 1))
        * coefficient
        * u ** (n + len(word) - _cancellation(g, topological))
        * prod(currents[e][a] for e, a in word)
        / times[-1]
    )


@lru_cache(maxsize=128)
def _basis(order):
    """Coefficients of binom(t-1, order)."""
    p = [F(1)]
    for j in range(1, order + 1):
        p = [-v for v in p] + [F(0)]
        for k in range(len(p) - 1, 0, -1):
            p[k] -= p[k - 1] / j
    return tuple(p)


def _indices(N, degree, chains, cap):
    # Walk the lower set by appending slots in nondecreasing order.
    # All proper predecessors belong to this set. No recursion.
    owner = {e: i for i, chain in enumerate(chains) for e in chain.edges}
    row = [0] * (N - 1)
    totals = [0] * len(chains)
    stack = []
    yield tuple(row)
    pos = 0
    while True:
        while pos < N - 1 and totals[owner[pos]] == cap:
            pos += 1
        if pos == N - 1 or len(stack) == degree:
            if not stack:
                return
            pos = stack.pop()
            totals[owner[pos]] -= 1
            row[pos] -= 1
            pos += 1
        else:
            stack.append(pos)
            totals[owner[pos]] += 1
            row[pos] += 1
            yield tuple(row)


def _chain_weights(g, chains, lam, T, word, degree):
    """Newton interpolation on times 1+alpha in a lower simplex."""
    C = g.cycle_matrix()
    grid = {}
    out = Counter()
    cap = g.loops + len(word) - _cancellation(g, T) - 1
    for multi in _indices(g.ne, degree, chains, cap):
        grid[multi] = _sample(g, [1 + i for i in multi] + [1], lam, T, word, C)
    for multi in grid:
        coeff = F(0)
        for prev in product(*(range(i + 1) for i in multi)):
            factor = prod(comb(i, j) for i, j in zip(multi, prev, strict=True))
            coeff += (-1) ** (sum(multi) - sum(prev)) * factor * grid[prev]
        if not coeff:
            continue
        for exponent in product(*(range(i + 1) for i in multi)):
            value = coeff * prod(
                _basis(i)[j] for i, j in zip(multi, exponent, strict=True)
            )
            powers = (*exponent, degree - sum(exponent))
            alpha = tuple(sum(1 + powers[e] for e in chain.edges) for chain in chains)
            out[alpha] += value * F(
                prod(map(factorial, powers)), prod(factorial(i - 1) for i in alpha)
            )
    return {k: v for k, v in out.items() if v}


def _contract(chains):
    labels = sorted({x for c in chains for x in (c.vertices[0], c.vertices[-1])})
    names = {v: i for i, v in enumerate(labels)}
    return Graph(
        len(names), [(names[c.vertices[0]], names[c.vertices[-1]]) for c in chains]
    )


def _budget(cells, cap):
    if cap is not None:
        cap = _integer(cap, "max_cells")
        if cap < 1:
            raise ValueError("max_cells must be positive")
        if cells > cap:
            raise BulkSeriesBudgetExceeded(
                f"G-function calculation needs {cells} cells, maximum {cap}"
            )


class GKernel:
    """Local value for a connected, admissible, tight, nonvanishing channel.

    Use the public evaluate(...,method="g-series") dispatcher to validate,
    specialize Fourier momenta, and handle trees and zero routes. Preparation
    uses rational interpolation at positive times. A new instance is lazy.
    """

    def __init__(self, graph, lam, T, word):
        self.g = Graph(graph.nv, graph.edges)
        self.lam = tuple(tuple(row) for row in lam)
        self.T = T
        self.word = tuple(word)
        self.bound = cost_bound(self.g, T, len(self.word))
        self._periods = None
        self.constant = F(0)
        self.cells = self.bound["samples"]

    def prepare(self, max_cells=None):
        _budget(self.cells, max_cells)
        if self._periods is not None:
            return self
        g = self.g
        chains = series_chains(g)
        weights = _chain_weights(
            g, chains, self.lam, self.T, self.word, self.bound["numerator_degree"]
        )
        if g.loops == 1:
            self.constant = sum(weights.values(), F(0))
            self._periods = ()
            return self
        core = _contract(chains)
        q = (
            g.loops
            + len(self.lam[0])
            + F(self.T, 2)
            + len(self.word)
            - _cancellation(g, self.T)
        )
        count = self.bound["samples"] + len(weights) * self.bound["orders_per_period"]
        _budget(count, max_cells)
        self._periods = tuple(
            (c, GPeriod.build(core, q, a)) for a, c in sorted(weights.items())
        )
        self.cells = count
        return self

    def error_bound(self, level):
        level = _integer(level, "level")
        if level < 0:
            raise ValueError("negative level")
        self.prepare()
        return sum((abs(c) * p.error(level) for c, p in self._periods), F(0))

    def required_order(self, width, max_cells=None):
        if isinstance(width, (float, bool)) or F(width) <= 0:
            raise ValueError("positive rational width required")
        self.prepare(max_cells)
        width = F(width)
        low, high = -1, 1
        while 2 * self.error_bound(high) > width:
            low, high = high, high * 2
        while high - low > 1:
            mid = (low + high) // 2
            if 2 * self.error_bound(mid) > width:
                low = mid
            else:
                high = mid
        return high

    def terms(self, last, *, max_cells=None):
        last = _integer(last, "last")
        if last < 0:
            raise ValueError("negative truncation")
        self.prepare(max_cells)
        _budget(self.cells + last * (self.cells - self.bound["samples"]), max_cells)
        terms = [self.constant] + [F(0)] * last
        for c, p in self._periods:
            for i, v in enumerate(p.accelerated(p.prefix(last))):
                terms[i] += c * v
        total = F(0)
        for j, v in enumerate(terms):
            total += v
            yield BulkSeriesTerm(j, v, total, self.error_bound(j))

    def interval(self, level, *, max_cells=None):
        last = None
        for last in self.terms(level, max_cells=max_cells):
            pass
        return last

    def enclose(self, width, *, max_cells=None):
        return self.interval(self.required_order(width, max_cells), max_cells=max_cells)
