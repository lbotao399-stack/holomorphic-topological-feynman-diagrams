"""Contract the parallel action on constant-curvature surface products."""
import sys
from collections import Counter
from functools import cache
from itertools import combinations, product

from sympy import Poly, symbols

from flux import add, components
from source import action

CURVATURES = symbols("K1:5")
FLUXES = symbols("x12 x13 x14 x23 x24 x34")
EXTERNAL = symbols("k")
PAIRS = tuple(combinations(range(4), 2))
MONOMIALS = (*CURVATURES, *FLUXES, EXTERNAL)


def choices(kind, w):
    i, j, k, l = map(ord, w)
    yield 1, (i, j, k, l)
    if kind == "G":
        yield -1, (i, k, j, l)
        yield 1, (i, l, j, k)


def strands(state):
    """Cycles of 2D epsilon tensors, with the minus on every 10 component."""
    phase = 1
    adjacency = {}
    negative = []
    for sign, (i, j, k, l) in state:
        phase *= sign
        for first, last in ((i, j), (k, l)):
            if first == last:
                return None
            adjacency.setdefault(first, []).append(last)
            adjacency.setdefault(last, []).append(first)
            negative.append(first)
    colors = {}
    bits = {}
    count = 0
    for first in adjacency:
        if first in colors:
            continue
        current = first
        bit = 0
        while current not in colors:
            colors[current] = count
            bits[current] = bit
            bit ^= 1
            i, j = adjacency[current]
            if i in colors and j in colors:
                assert first in (i, j)
                current = first
            else:
                current = j if i in colors else i
        if bit or current != first:
            return None
        count += 1
    if sum(bits[i] for i in negative) % 2:
        phase *= -1
    return phase * 2**count, colors


def networks(word):
    """An edge between epsilon cycles is a flux, a curvature equates colors."""
    result = Counter()
    for state in product(*(choices(t, w) for t, w in word)):
        trace = strands(state)
        if trace is None:
            continue
        coeff, labels = trace
        for (t, _), (_, (i, _, k, _)) in zip(word, state):
            if t == "R" and labels[i] != labels[k]:
                smaller, larger = sorted((labels[i], labels[k]))
                labels = {h: smaller if v == larger else v for h, v in labels.items()}
        edges, marked = [], []
        for (t, _), (_, (i, _, k, _)) in zip(word, state):
            if t == "G":
                if labels[i] == labels[k]:
                    break
                edges.append(tuple(sorted((labels[i], labels[k]))))
            else:
                marked.append(labels[i])
        else:
            result[tuple(sorted(edges)), tuple(sorted(marked))] += coeff
    return result


@cache
def decorate(edges, marked):
    """Internal factor assignments, one integer coefficient per monomial."""
    vertices = sorted({i for edge in edges for i in edge} | set(marked))
    result = Counter()
    for coloring in product(range(4), repeat=len(vertices)):
        colors = dict(zip(vertices, coloring))
        if any(colors[i] == colors[j] for i, j in edges):
            continue
        indices = [colors[i] for i in marked]
        indices.extend(4+PAIRS.index(tuple(sorted((colors[i], colors[j]))))
                       for i, j in edges)
        result[tuple(sorted(indices))] += 1
    return result


@cache
def pure_curvature(word, dim):
    """Connected all-R graph. Each surviving metric circle is a dimension."""
    value = 0
    for state in product((0, 1), repeat=len(word)):
        labels = {e: e for _, w in word for e in w}
        for bit, (_, (i, j, k, l)) in zip(state, word):
            if bit:
                k, l = l, k
            for a, b in ((i, k), (j, l)):
                labels = {e: labels[a] if v == labels[b] else v for e, v in labels.items()}
        value += (-1)**sum(state) * dim**len(set(labels.values()))
    return value


@cache
def component(word, dim):
    if all(t == "R" for t, _ in word):
        return {(i,)*len(word): pure_curvature(word, dim if i == 10 else 2)
                for i in (0, 1, 2, 3, 10)}
    result = Counter()
    for network, c in networks(word).items():
        if c:
            add(result, decorate(*network), c)
    return result


def contraction(word, dim):
    result = {(): 1}
    for block in components(word):
        tmp = Counter()
        for monomial, c in component(block, dim).items():
            for m, v in result.items():
                tmp[tuple(sorted(monomial + m))] += c*v
        result = tmp
    return result


def classes(data, dim=3):
    """For dim=5, set K4=0 and all x_i4=0 before use."""
    operators = {}
    for name in ("t8t8R4", "E", "G2R3", "g240", "g160", "g080"):
        result = Counter()
        for coeff, word in data[name]:
            add(result, contraction(word, dim), coeff)
        powers = {tuple(key.count(i) for i in range(11)): value
                  for key, value in result.items() if value}
        operators[name] = Poly.from_dict(powers, MONOMIALS, domain="QQ")
    return operators


if __name__ == "__main__":
    with action(*sys.argv[1:]) as data:
        for key, poly in classes(data).items():
            print(key, len(data[key]), len(poly.terms()))
            print(poly.as_expr())
