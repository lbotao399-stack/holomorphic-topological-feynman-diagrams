"""Exact character brackets at the first failure of closure."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import factorial
from pathlib import Path
import json

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
import ternary_product as b


def theta_derivative(poly, i):
    out = defaultdict(int)
    for word, v in poly.items():
        if b.theta(i) in word:
            j = word.index(b.theta(i))
            b.add(out, word[:j] + word[j + 1 :], v * (-1) ** j)
    return dict(out)


@cache
def component(i, j):
    """Length-two coefficients, suppressing an overall sign or trace norm."""
    out = defaultdict(lambda: defaultdict(int))
    for c in range(3):

        def der(k):
            field = b.superfield(c)
            return theta_derivative(field, k) if k < 3 else b.derivative(field, k - 3)

        for w, v in b.mul(der(i), der(j)).items():
            s = tuple(x[1] for x in w if x[0] == "0theta")
            out[s][w[len(s) :]] += v
    return {s: b.plus((p, 1)) for s, p in out.items() if b.plus((p, 1))}


def weight(w):
    result = [0] * 5
    for k, f, c, j in w:
        for s in j:
            result[3 + s] += 1
        for i in range(3):
            if k == "top" or (k == "gamma" and i == f) or (k == "beta" and i != f):
                result[i] += 1
    return tuple(result)


def degree(p):
    w = {weight(k) for k in p}
    assert len(w) == 1
    return next(iter(w))


def generate(max1, max2):
    for i, j in combinations_with_replacement(range(5), 2):
        for p in component(i, j).values():
            a, b2 = degree(p)[3:]
            for r, s in product(range(max1 + 1 - a), range(max2 + 1 - b2)):
                yield b.with_derivatives(p, (0,) * r + (1,) * s)


def reduce_column(col, basis):
    v = dict(col)
    while v:
        k = min(v)
        if k not in basis:
            break
        scale = v[k]
        for row, x in basis[k].items():
            v[row] = v.get(row, 0) - scale * x
            if not v[row]:
                del v[row]
    return v


def span(cols):
    basis = {}
    independent = []
    for col in cols:
        v = reduce_column(col, basis)
        if v:
            k = min(v)
            basis[k] = {i: F(x, v[k]) for i, x in v.items()}
            independent.append(col)
    return independent, basis


def quartics(max1, max2):
    by_degree = defaultdict(list)
    inputs, _ = span(generate(max1, max2))
    for p in inputs:
        by_degree[degree(p)].append(p)

    @cache
    def target(w):
        def products():
            for a, polys in by_degree.items():
                other = tuple(i - j for i, j in zip(w, a))
                if a <= other:
                    for x, y in product(polys, by_degree.get(other, ())):
                        yield b.mul(x, y)

        return span(products())[1]

    return target


def su2():
    raw = list(generate(0, 0))
    inputs, _ = span(raw)
    assert len(inputs) == 17
    target = quartics(1, 1)
    count = 0
    rank_by_weight = defaultdict(list)
    for a, c in combinations_with_replacement(inputs, 2):
        count += 1
        p = b.mul(a, c)
        if not p:
            continue
        q = b.first_fan(p)
        if q:
            w = degree(q)
            assert not reduce_column(q, target(w))
            rank_by_weight[w].append(q)
    rank = sum(len(span(v)[0]) for v in rank_by_weight.values())
    g = component(0, 0)[()]
    h = component(0, 1)[(1, 2)]
    q = b.first_fan_displaced(b.mul(g, b.derivative(h, 0)))
    space = quartics(2, 1)(degree(q))
    assert reduce_column(q, space)
    return {
        "raw": len(raw),
        "generators": len(inputs),
        "pairs": count,
        "nonzero_pairs": sum(map(len, rank_by_weight.values())),
        "image_rank": rank,
        "target_weights": len(rank_by_weight),
        "derivative_contact_terms": len(q),
        "rank_before_after": [len(space), len(space) + 1],
    }


def odd_product(word):
    if len(set(word)) < len(word):
        return (), 0
    return tuple(sorted(word)), (-1) ** sum(
        x > y for i, x in enumerate(word) for y in word[i + 1 :]
    )


def evaluate(poly, f):
    # f formal polynomial, arbitrary coefficients through degree three.
    # a = sqrt(1-f^2); only these orders needed.
    a = defaultdict(F, {(0, 0): F(1)})
    for (i, j), v in f.items():
        for (r, s), w in f.items():
            a[i + r, j + s] -= F(v * w, 2)

    def read(x):
        kind, flavor, color, jets = x
        r, s = jets.count(0), jets.count(1)
        assert r + s <= 3
        scale = factorial(r) * factorial(s)
        if kind == "ghost" and color == 2 and len(jets) == 1:
            return jets, 1
        if kind == "gamma" and flavor == 0 and color < 2:
            return (), scale * (a, f)[color].get((r, s), 0)
        if kind == "beta" and flavor == 2 and color < 2:
            return (2,), scale * (-1, 1)[color] * (f, a)[color].get((r, s), 0)
        return (), 0

    out = defaultdict(F)
    for w, v in poly.items():
        odd = ()
        for x in w:
            labels, c = read(x)
            v *= c
            if not v:
                break
            odd += labels
        if v:
            k, sign = odd_product(odd)
            out[k] += sign * v
    return {k: v for k, v in out.items() if v}


def moving_frame():
    supports = [(r, n - r) for n in range(1, 3) for r in range(n + 1)]
    choices = [{s: 1} for s in supports] + [dict(zip(supports, [1, 2, -3, 1, 2]))]
    # Test every character generator in the indicated Taylor range.
    quadratics = []
    for i, j in combinations_with_replacement(range(5), 2):
        for p in component(i, j).values():
            quadratics.append(p)
            for r, s in supports:
                quadratics.append(b.with_derivatives(p, (0,) * r + (1,) * s))
    for p in quadratics:
        baseline = evaluate(p, {})
        assert all(evaluate(p, f) == baseline for f in choices)
    g = component(0, 0)[()]
    h = component(0, 1)[(1, 2)]
    matrix = []
    for r, s in supports:
        p = b.mul(g, b.with_derivatives(h, (0,) * r + (1,) * s))
        q = b.first_fan_displaced(p)
        row = []
        for f in choices:
            value = evaluate(q, f)
            expected = -4 * factorial(r) * factorial(s) * f.get((r, s), 0)
            assert value == ({(0, 1, 2): expected} if expected else {})
            # trace norm squared, with the two ig factors canceling the fan minus
            row.append(str(F(expected, 4)))
        matrix.append(row)
    return {
        "multiindices": supports,
        "character_checks": len(choices) * len(quadratics),
        "contacts_in_g2_over_64pi2": matrix,
    }


def pencils():
    a = [[-1, 0, 0], [0, 0, 0], [0, 0, 1]]
    choices = [
        [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
        [[0, 1, 0], [F(1, 2), 0, 1], [0, F(1, 2), 0]],
    ]
    answers = []
    for c in choices:
        det = defaultdict(F)
        for p in permutations(range(3)):
            for slots in product(range(3), repeat=3):
                value = odd_product(p)[1]
                for i, j in enumerate(p):
                    value *= (int(i == j), -a[i][j], -c[i][j])[slots[i]]
                det[tuple(slots.count(k) for k in range(3))] += value
        assert {k: v for k, v in det.items() if v} == {
            (3, 0, 0): 1,
            (1, 2, 0): -1,
            (1, 0, 2): -1,
        }
        comm = [
            [
                sum(a[i][k] * c[k][j] - c[i][k] * a[k][j] for k in range(3))
                for j in range(3)
            ]
            for i in range(3)
        ]
        square = sum(comm[i][j] * comm[j][i] for i, j in product(range(3), repeat=2))
        answers.append(int(-2 * square))
    assert answers == [16, 4]
    return {"contacts_in_g2_over_64pi2": answers}


if __name__ == "__main__":
    print(
        json.dumps(
            {"SU2": su2(), "jets": moving_frame(), "pencils": pencils()}, indent=2
        )
    )
