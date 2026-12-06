"""Integrate an even number of two-edge paths parallel to a retained edge.

The real Gaussian on that edge gives a finite combination of source
derivatives of ordinary parent current moments. See the proof and replays
in explore/circuit-general/parallel-path-kernels.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from .graph import Graph
from .linalg import perm_sign


def odd_source_symmetry(graph, sources, word):
    """A transposition with negative character at H=T=1 on a simple graph."""
    edge_index = {frozenset(edge): i for i, edge in enumerate(graph.edges)}
    if len(edge_index) != graph.ne:
        return None
    marked = Counter(e for e, _ in word)
    for u, v in combinations(range(graph.nv), 2):
        if sources[u] != sources[v]:
            continue
        swap = {u: v, v: u}
        edges = [(swap.get(a, a), swap.get(b, b)) for a, b in graph.edges]
        order = [edge_index.get(frozenset(pair)) for pair in edges]
        if None in order or any(marked[e] != marked[j] for e, j in enumerate(order)):
            continue
        reversals = sum(marked[e] for e, j in enumerate(order) if edges[e] != graph.edges[j])
        if perm_sign(order) * (-1)**reversals == -1:
            return u, v
    return None


@dataclass
class ParallelPaths:
    parent: Graph
    retained_vertices: tuple
    retained_edges: tuple
    direct: int                 # parent edge index
    paths: tuple                # (original midpoint, first edge, second edge)


def find_paths(graph):
    incidence = [[] for _ in range(graph.nv)]
    direct = {}
    for e, (u, v) in enumerate(graph.edges):
        incidence[u].append((v, e))
        incidence[v].append((u, e))
        pair = frozenset((u, v))
        if pair in direct:
            return None
        direct[pair] = e
    branches = defaultdict(list)
    for v, ends in enumerate(incidence):
        if len(ends) == 2:
            (u, first), (w, second) = ends
            e = direct.get(frozenset((u, w)))
            if e is not None:
                if (u, w) != graph.edges[e]:
                    first, second = second, first
                branches[e].append((v, first, second))
    if not branches:
        return None
    e = max(branches, key=lambda j: (len(branches[j])//2, -j))
    paths = tuple(branches[e][:2*(len(branches[e])//2)])
    if not paths:
        return None
    midpoints = {v for v, _, _ in paths}
    removed = {i for _, first, second in paths for i in (first, second)}
    vertices = tuple(v for v in range(graph.nv) if v not in midpoints)
    retained = tuple(i for i in range(graph.ne) if i not in removed)
    labels = {v: i for i, v in enumerate(vertices)}
    parent = Graph(len(vertices), [(labels[graph.edges[i][0]], labels[graph.edges[i][1]])
                                   for i in retained])
    return ParallelPaths(parent, vertices, retained, retained.index(e), paths)


def _rising(x, n):
    return prod(x+i for i in range(n))


def _split_moments(p, left, right, degree):
    """Moments of s=sum p_i(1-x_i) with split weights (1-x_i)^left x_i^right."""
    moments = [F(1)] + [F(0)]*degree
    for source, a, b in zip(p, left, right):
        single = [source**k * F(factorial(a+k)*factorial(b), factorial(a+b+k+1))
                  for k in range(degree+1)]
        moments = [sum(comb(k, h)*moments[k-h]*single[h] for h in range(k+1))
                   for k in range(degree+1)]
    return moments


def _node_weights(moments):
    """Apply a monomial functional to the Lagrange basis at 0,...,degree."""
    weights = []
    for i in range(len(moments)):
        poly = [F(1)]
        for j in range(len(moments)):
            if j != i:
                poly = [(a-j*b)/(i-j) for a, b in zip([0]+poly, poly+[0])]
        weights.append(sum(c*v for c, v in zip(poly, moments)))
    return weights


def _pi_shift(label, m):
    power = 2*m
    others = []
    for factor in label.split("*"):
        if factor.startswith("sqrtpi^"):
            power += int(factor[7:])
        elif factor.startswith("pi^"):
            power += 2*int(factor[3:])
        elif factor != "1":
            others.append(factor)
    return "*".join([f"sqrtpi^{power}"] + others)


def integrate_paths(graph, reduction, sources, word, evaluate_parent):
    """Return (coefficients, number of parent integrals), or None on a series parent.

    Sources contain the balanced root. The callback returns the parent's
    coefficient map in the repository normalization, or None for a series.
    """
    parent, e = reduction.parent, reduction.direct
    keep, paths = reduction.retained_edges, reduction.paths
    p = [sources[v] for v, _, _ in paths]
    if not all(p):
        return {}, 0
    m = len(paths)//2
    counts = Counter(edge for edge, _ in word)
    exterior = tuple((i, 0) for i, edge in enumerate(keep) if i != e for _ in range(counts[edge]))
    order = list(keep) + [i for _, first, second in paths for i in (first, second)]
    sign = (-1)**m * perm_sign(order)
    a, b = graph.edges[keep[e]]
    for v, first, second in paths:
        for edge, direction in ((first, (a, v)), (second, (v, b))):
            if graph.edges[edge] != direction:
                sign *= (-1)**counts[edge]
    base = [sources[v] for v in reduction.retained_vertices]
    tail, head = parent.edges[e]
    base[head] += sum(p)
    direct_count = counts[keep[e]]
    # left/right count the constant terms selected from the two branch currents.
    selections = [list(product(range(counts[first]+1), range(counts[second]+1)))
                  for _, first, second in paths]
    functionals = {}
    for choice in product(*selections):
        left, right = zip(*choice)
        ell = direct_count
        factor = F(sign*prod(p))*_rising(F(3,2), direct_count)/_rising(F(3,2), m)
        for source, (_, first, second), (l, r) in zip(p, paths, choice):
            f, g = counts[first], counts[second]
            retained = f+g-l-r
            ell += retained
            factor *= (comb(f,l)*comb(g,r)*(-1)**l*source**(l+r)
                       *_rising(F(1,2), retained))
        factor /= _rising(m+F(3,2), ell)
        degree = parent.loops + len(exterior) + ell
        moments = _split_moments(p, left, right, degree)
        for j in range(m+1):
            order_e = ell+j
            weights = functionals.setdefault(order_e, [F(0)]*(degree+j+1))
            scalar = factor*(-1)**j*comb(m,j)*_rising(j+ell+F(3,2), m-j)
            for h in range(degree+1):
                weights[h+j] += scalar*_rising(h+1,j)*moments[h]
    result = Counter()
    calls = 0
    for order_e, functional in sorted(functionals.items()):
        marked = exterior + ((e,0),)*order_e
        for s, weight in enumerate(_node_weights(functional)):
            if not weight:
                continue
            rows = base.copy()
            rows[tail] += s
            rows[head] -= s
            coefficients = evaluate_parent(parent, [[x] for x in rows], marked)
            if coefficients is None:
                return None
            calls += 1
            for label, coefficient in coefficients.items():
                result[_pi_shift(label, m)] += weight*coefficient
    return {k: v for k, v in result.items() if v}, calls
