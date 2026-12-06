"""Rational compositions on a directed cycle, including the shared spoke current."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import lcm
import numpy as np

from kernels import det4, kernel, sign
from cycle import histories, kappa, trees


def attached_terms(outer, spoke, degree):
    if outer.order:
        return kernel(outer.diagram, outer.spokes[spoke], degree)
    # The classical vertex carries the sum of its two outgoing momenta.
    return {((), choice): 1 for choice in product(range(2), repeat=degree)}


@cache
def composed(inner, outer, cut, spoke):
    """Expand the integrated scalar in determinants of actual external momenta."""
    inner_terms = kernel(inner.diagram) if inner.order else {((), ()): 1}
    size = len(outer.outputs)
    result = Counter()
    for (brackets, _), coefficient in inner_terms.items():
        degree = sum(cut in b for b in brackets)
        for (outer_brackets, marks), weight in attached_terms(outer, spoke, degree).items():
            merged = list(outer_brackets)
            s = 1
            marked = iter(marks)
            for b in brackets:
                new = tuple(next(marked) if v == cut else size + v - int(v > cut) for v in b)
                s *= sign(new)
                merged.append(tuple(sorted(new)))
            result[tuple(sorted(merged))] += s * coefficient * weight
    terms = [(b, c) for b, c in result.items() if c]
    basis = sorted({b for bs, c in terms for b in bs})
    index = {b: i for i, b in enumerate(basis)}
    denom = lcm(*(c.denominator for bs, c in terms))
    coeff = tuple(int(c * denom) for bs, c in terms)
    factors = np.array([[index[b] for b in bs] for bs, c in terms], dtype=np.intp).T
    return denom, coeff, np.array(basis, dtype=np.intp), factors


class Brackets:
    def __init__(self, momenta):
        n = len(momenta)
        self.values = np.zeros((n,) * 4, dtype=object)
        self.maximum = 0
        for b in combinations(range(n), 4):
            val = det4([momenta[j] for j in b])
            self.maximum = max(self.maximum, abs(val))
            for p in permutations(b):
                self.values[p] = sign(p) * val

    def sum(self, expansion, maps):
        denominator, coefficients, basis, factors = expansion
        # Every product and every partial dot product fits before an int64 operation.
        bound = max(1, self.maximum) ** len(factors) * sum(abs(i) for i in coefficients)
        dtype = np.int64 if bound < 2 ** 63 else object
        coeff = np.array(coefficients, dtype=dtype)
        total = 0
        items = list(maps.items())
        for start in range(0, len(items), 48):
            batch = items[start:start + 48]
            slots = np.array([m for m, s in batch], dtype=np.intp)[:, basis]
            table = self.values[tuple(slots.transpose(2, 0, 1))].astype(dtype)
            values = table[:, factors[0]]
            for f in factors[1:]:
                values = values * table[:, f]
            values = values @ coeff
            total += sum(int(x) * s for x, (_, s) in zip(values, batch, strict=True))
        return Fraction(total, denominator)


def functional(n, pattern, gamma, momenta):
    assert pattern.count("d") == n + 1 and pattern.count("s") == len(momenta) == 2 * n + 3
    table = Brackets(momenta)
    values, counts = {}, {}
    for a in range(n + 1):
        for inner, outer in product(trees(n - a), trees(a)):
            count, terms = histories(inner, outer, pattern, gamma)
            groups = defaultdict(dict)
            for (cut, spoke, mapping), c in terms.items():
                groups[cut, spoke][mapping] = c
            total = sum((table.sum(composed(inner, outer, v, j), maps)
                         for (v, j), maps in groups.items()), Fraction(0))
            pair = outer.name + "|" + inner.name
            values[pair] = total / (2 if a == 0 or a == n else 1)
            counts[pair] = count
    return values, counts


def system_row(n, values):
    row = [values["Q0|" + g.name] + values[g.name + "|Q0"] for g in trees(n)]
    rhs = -sum(kappa(o) * kappa(i) * values[o.name + "|" + i.name]
               for a in range(1, n) for o, i in product(trees(a), trees(n - a)))
    residual = sum(v * kappa(t) for v, t in zip(row, trees(n), strict=True)) - rhs
    return row, rhs, residual
