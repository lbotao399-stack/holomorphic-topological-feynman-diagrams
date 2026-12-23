"""Exact first-jet residue, orientation and rank checks."""

from itertools import combinations, product
from math import comb
from random import Random


def add(poly, key, value):
    if value:
        poly[key] = poly.get(key, 0) + value
        if not poly[key]:
            del poly[key]


def rank_four():
    # The coordinate order is z, three intermediate axes, x.
    def pfaffians(a, b, c):
        g = {
            (0, 3): -2 * c,
            (0, 4): 8 * a,
            (1, 2): c,
            (1, 3): -a,
            (1, 4): 2 * b,
            (2, 3): -b,
        }

        def at(i, j):
            return g.get((i, j), 0)

        return [
            at(i, j) * at(k, h) - at(i, k) * at(j, h) + at(i, h) * at(j, k)
            for i, j, k, h in combinations(range(5), 4)
        ]

    # Each entry is of separate degree at most two in each argument.
    for a, b, c in product(range(3), repeat=3):
        assert pfaffians(a, b, c) == [
            -2 * c**2,
            8 * a * c,
            4 * b * c - 8 * a**2,
            -8 * a * b,
            -2 * b**2,
        ]
    print("rank-four slice: five quadratic Pfaffians verified")


def change(exponents, i, delta):
    return exponents[:i] + (exponents[i] + delta,) + exponents[i + 1 :]


def family_test(r, s):
    # Commuting families a_i and b_j, one spectator in each, odd central
    # generators y_ij with Q y_ij = a_i b_j before adjoining a linear action.
    n = r + s
    first = (*range(r), n)
    second = (*range(r, n), n + 1)
    generators = list(product(first, second))
    ghost = len(generators)
    action = {
        i: (group[(p + 1) % len(group)], 2 * p - 1)
        for group in (first, second)
        for p, i in enumerate(group)
    }

    def wedge(word, index):
        if index in word:
            return 0, ()
        return (-1) ** sum(i < index for i in word), tuple(sorted((*word, index)))

    def q(poly):
        out = {}
        for (exp, word), value in poly.items():
            # The odd ghost implements the same linear action on all modules.
            phase, moved = wedge(word, ghost)
            if phase:
                for i, power in enumerate(exp):
                    j, a = action[i]
                    if power:
                        e = change(change(exp, i, -1), j, 1)
                        add(out, (e, moved), value * power * phase * a)
            for k, label in enumerate(word):
                if label == ghost:
                    continue
                scale = value * (-1) ** k
                rest = word[:k] + word[k + 1 :]
                i, j = generators[label]
                e = change(change(exp, i, 1), j, 1)
                add(out, (e, rest), scale)
                h, a = action[i]
                l, b = action[j]
                for pair, coeff in (((h, j), a), ((i, l), b)):
                    phase, moved = wedge(rest, generators.index(pair))
                    phase2, moved = wedge(moved, ghost)
                    add(out, (exp, moved), scale * coeff * phase * phase2)
        return out

    def derivative(poly, index):
        return {
            (change(e, index, -1), word): value * e[index]
            for (e, word), value in poly.items()
            if e[index]
        }

    def op(poly, index):
        out = derivative(q(poly), index)
        for key, value in q(derivative(poly, index)).items():
            add(out, key, -value)
        return out

    def residue(poly, block):
        return {
            (tuple(0 if j in block else x for j, x in enumerate(e)), word): value
            for (e, word), value in poly.items()
            if all(e[i] == -1 for i in block)
        }

    def product_rule(poly):
        for block in (range(r, n), range(r)):
            poly = residue(poly, block)
            for i in reversed(block):
                poly = op(poly, i)
        return poly

    def descent(poly):
        for size in range(n, 0, -1):
            out = {}
            for (e, word), value in q(poly).items():
                first_nonneg = next((j for j in range(n) if e[j] >= 0), None)
                if first_nonneg is not None and first_nonneg < size:
                    add(out, (e, word), -((-1) ** (size + first_nonneg)) * value)
            # Tracking the remaining coordinate sets is unnecessary for
            # non-final branches, which can never get past a skipped index.
            poly = {
                (e, word): value
                for (e, word), value in out.items()
                if all(t < 0 for t in e[: size - 1])
            }
        return poly

    rng = Random(40007 + n)
    hit = 0
    excess_hits = set()
    for powers in product((1, 2, 3), repeat=r):
        for beta in (1, 2):
            e = tuple(-v for v in powers) + (-beta,) + (-1,) * (s - 1) + (0, 0)
            word = tuple(range(ghost))
            for sub in [word, tuple(sorted(rng.sample(word, n + 1)))]:
                src = {(e, sub): 1}
                assert not q(q(src))
                actual = descent(src)
                assert actual == product_rule(src)
                dc = {key: v for key, v in q(src).items() if max(key[0][:n]) < 0}
                assert q(actual) == {k: (-1) ** n * v for k, v in descent(dc).items()}
                if actual:
                    assert beta == 1 and sum(powers) - r <= s
                    hit += 1
                    excess_hits.add(sum(powers) - r)
    assert s in excess_hits
    print(
        "commuting split", r, s, "nonzero tests", hit, "excesses", sorted(excess_hits)
    )


if __name__ == "__main__":
    rank_four()
    for shape in [(2, 1), (2, 2), (3, 2)]:
        family_test(*shape)
    print("first-jet profiles", comb(14 + 4, 4), "ordinary profiles", comb(18 + 7, 7))
    print("normal basis", sum(comb(22, i) for i in range(23)))
