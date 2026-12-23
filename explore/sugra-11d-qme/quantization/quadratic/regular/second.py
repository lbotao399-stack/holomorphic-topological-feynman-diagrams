"""Evaluate the second Hamiltonian variation on the rotation family over Q."""

import json
import os
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
WARD = HERE.parents[2] / "curvature-coupling/third-order/constant-forms/ward.json"


def nonzero(poly):
    return {k: v for k, v in poly.items() if v}


def regenerate():
    data = json.loads(WARD.read_text())
    basis = data["rank_certificates"][2]["basis"]
    solution = data["positive_current_primitive"][2]
    assert solution["forms"] == 5 and solution["vectors"] == 2 and len(basis) == 497
    assert max(data["rank_certificates"][0]["basis"]) < 10000  # closed pairs
    coeff = {i: c for i, c in zip(basis, solution["numerators"], strict=True) if c}
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "extract"
        check_call(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O2",
                HERE / "second.cpp",
                "-o",
                path,
            ]
        )
        records = check_output([path], text=True, input=" ".join(map(str, coeff)))
    words = []
    for line in records.splitlines():
        i, sign, *word = map(int, line.split())
        assert sign in (-1, 1) and len(word) == 10
        words.append((word, sign * coeff[i]))
    print("P5 basis, nonzero columns, signed terms", len(basis), len(coeff), len(words))
    return words, solution["denominator"]


def eliminate(words, denominator, output):
    # Slots 0,1 are vectors, 2..6 are potentials. Discard equal covectors
    # inside a determinant. Retain dz,dy in bits 7,8 respectively.
    omitted = 0 if output == "gamma" else 6

    @cache
    def replace(p, a):
        z = (a & 63).bit_count() if output == "y" else a.bit_count()
        if z > 1:
            return ()
        y = (a >> 6) if output == "y" else 0
        alpha = 128 * z + 256 * y
        if not p & (1 << omitted):
            return ((p | alpha, 1),)
        old = p ^ (1 << omitted)

        def sign(i):
            return (-1) ** (old & ((1 << i) - 1)).bit_count()

        return tuple(
            (old | (1 << i) | alpha, -sign(i) * sign(omitted))
            for i in range(7)
            if not p & (1 << i)
        )

    def pairing(a):
        return replace(1 << a, 0) if a < 8 else replace(0, 1 << (a - 8))

    table = Counter()
    for word, value in words:
        det = [replace(*word[j : j + 2]) for j in range(0, 8, 2)]
        if not all(det):
            continue
        for factors in product(*det, pairing(word[8]), pairing(word[9])):
            direction, signs = zip(*factors)
            key = tuple(sorted(direction[:4])) + tuple(
                i.bit_length() - 1 for i in direction[4:]
            )
            table[key] += value * prod(signs)
    # The background contains either five or four copies of -R dz.
    sign = -1 if output == "gamma" else 1
    return {key: Fraction(sign * v, denominator) for key, v in table.items() if v}


def determinants(slots):
    @cache
    def build(mask, taken=0):
        if not mask:
            return [((), 1)]
        result = Counter()
        j = (mask & -mask).bit_length() - 1
        for i, variable in slots[j]:
            if 1 << i & taken:
                continue
            sign = (-1) ** (taken >> (i + 1)).bit_count()
            term = (variable,) if variable >= 0 else ()
            for key, value in build(mask - (1 << j), taken | (1 << i)):
                result[term + key] += sign * value
        return list(nonzero(result).items())

    @cache
    def evaluate(dets):
        work = {(): 1}
        for mask in dets:
            result = Counter()
            for a, c in work.items():
                for b, d in build(mask):
                    result[tuple(sorted(a + b))] += c * d
            work = nonzero(result)
        return list(work.items())

    return build, evaluate


def project(table, output):
    # Monomials use 0..4,5..9 for the two vector momenta. Higher labels
    # tag dz in the binary symmetric derivative of each remaining H.
    vector = output != "gamma"
    count = 4 if vector else 5
    result = Counter()
    for m in range(2 if vector else 4, count + 1):
        for axes in combinations_with_replacement(range(3), m):
            mult = Counter(axes)
            if max(mult.values()) > 3:
                continue
            # K = -P, with the unvaried potential factorial after symmetry.
            factor = Fraction(
                -1, factorial(count - m) * prod(factorial(a) for a in mult.values())
            )
            binary = range(2 + m, 2 + count)
            slots = [tuple((i, i) for i in range(5)) if vector else ()]
            slots.append(tuple((i, 5 + i) for i in range(5)))
            slots.extend(((i, -1),) for i in axes)
            slots.extend(((3, -1), (4, 10 + r)) for r in binary)
            if vector:
                slots.append(())
            slots.extend([((4, -1),), ((3, -1),)])
            expand, evaluate = determinants(slots)
            for key, coeff in table.items():
                if not all(expand(mask) for mask in key[:4]):
                    continue
                orders = tuple(
                    sum(1 & (mask >> j) for mask in key[:4]) + key[4:].count(j)
                    for j in range(7)
                )
                assert min(orders[2 : 2 + count]) >= 2
                if any(orders[j] != 2 for j in range(2, 2 + m)):
                    continue
                for (u, k), (v, l) in product(slots[key[4]], slots[key[5]]):
                    pairing = tuple(i for i in (k, l) if i >= 0)
                    for monomial, weight in evaluate(key[:4]):
                        indices = tuple(sorted(monomial + pairing))
                        jets = tuple(
                            sorted((orders[r], indices.count(10 + r)) for r in binary)
                        )
                        momenta = tuple(i for i in indices if i < 10)
                        result[u, v, jets, momenta] += weight * coeff * factor
    return nonzero(result)


def transverse(poly):
    # Eliminate p_0 u^0 and q_0 v^0 in disjoint sets of variables.
    def terms(i, items, start):
        if i != 0 or start not in items:
            return [(i, tuple(items), 1)]
        rest = list(items)
        rest.remove(start)
        return [(j, tuple(sorted(rest + [start + j])), -1) for j in range(1, 5)]

    reduced = Counter()
    for (a, b, h, indices), c in poly.items():
        left = terms(a, [p for p in indices if p < 5], 0)
        right = terms(b, [p for p in indices if p >= 5], 5)
        for (u, l, s), (v, r, t) in product(left, right):
            reduced[u, v, h, l + r] += s * t * c
    return nonzero(reduced)


def expected(output):
    result = Counter()
    # Each sum is an ordered product of transverse metric contractions.
    for i, j in product(range(3), repeat=2):
        value = Fraction(3, 10)
        if output == "gamma":
            key = ((5, 0),), tuple(sorted((i + 5, i + 5, j + 5, j + 5)))
            result[(4, 3) + key] += value
            result[(3, 4) + key] -= value
    if output == "gamma":
        return nonzero(result)

    def multiply(*polys):
        for row in product(*polys):
            yield tuple(sorted(i for g, c in row for i in g)), prod(c for g, c in row)

    r = [((i, i), 1) for i in range(3)]
    s = [((i + 5, i + 5), 1) for i in range(3)]
    t = [((i, i + 5), 1) for i in range(3)]
    cross = list(multiply(r, s)) + [(k, -v) for k, v in multiply(t, t)]
    area = [((3, 3), 1)]
    b0 = (
        list(multiply(area, s))
        + list(multiply([((8, 8), 1)], r))
        + list(multiply([((3, 8), -2)], t))
    )
    grad = list(multiply([((3,), 1)], s)) + list(multiply([((8,), 1)], r))
    grad += list(multiply([((3,), -1), ((8,), -1)], t))
    trace = [(k, 3 * v) for k, v in r + s] + [(k, 2 * v) for k, v in t]
    pieces = [
        ((), Fraction(3, 10), b0, b0),
        (((2, 0),), Fraction(3, 5), b0, cross),
        (((2, 0), (2, 0)), Fraction(3, 10), cross, cross),
        (((3, 0),), Fraction(2, 5), cross, grad),
        (((4, 0),), Fraction(1, 5), cross, trace),
    ]
    j = 4 if output == "z" else 3
    for jets, factor, one, two in pieces:
        for p, v in multiply(one, two):
            for a in range(5):
                result[a, j, jets, tuple(sorted(p + (a + 5,)))] -= v * factor
                result[j, a, jets, tuple(sorted(p + (a,)))] += v * factor
    return transverse(result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    data, den = regenerate()
    for output in ("gamma", "z", "y"):
        table = eliminate(data, den, output)
        raw = project(table, output)
        actual = raw if output == "gamma" else transverse(raw)
        assert actual == expected(output)
        print(
            output, "conserved, contracted, checked", len(table), len(raw), len(actual)
        )
