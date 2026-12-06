"""An integrated Q3 matrix element and a complete tree-sector Ward row on C^5."""

import json
import sys
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import prod
from random import Random

from third_order import HERE, ROOT, ThreeLoopPolynomial, GraphAlg, integrate, permutation_sign, wick
from htk import Graph, kernel_exact
from rgraphs import rooted_trees

sys.path.append(str(ROOT / "explore/physics/6d-nilpotency/matrix_cycle"))
from matrix_words import OrderedTree, assignments, matching_words


class Diagram(OrderedTree):
    def __init__(self, order, number, graph, stabilizer):
        super().__init__(GraphAlg(graph.root, graph.edges))
        self.order, self.number, self.graph = order, number, graph
        self.weight = Fraction((-1) ** order, stabilizer) if order else Fraction(1, 2)


@cache
def trees(order):
    if order == 3:
        table = [json.loads(line) for line in (HERE / "rooted.jsonl").read_text().splitlines()]
        result = []
        for row in table:
            if row["family"] == "cone5":
                (root,) = row["roots"]
                graph = Graph(14, row["edges"])
                assert root["root"] == graph.root
                result.append(Diagram(3, row["index"], graph, root["stabilizer"]))
        return tuple(result)
    return tuple(
        Diagram(order, i, Graph(row["nb"] + 1, row["edges"]), row["aut"])
        for i, row in enumerate(rooted_trees(5, order))
    )


@cache
def density(tree, sources):
    return ThreeLoopPolynomial(
        tree.graph,
        {v: p for (v, _), p in zip(tree.ga.outputs, sources, strict=True)},
        H=5,
        T=0,
        check=False,
    )


@cache
def scalar(tree, sources, word=()):
    if tree.order == 1:
        momenta = {v: p for (v, _), p in zip(tree.ga.outputs, sources, strict=True)}
        return kernel_exact(tree.graph, momenta, powers=dict(Counter(word)), check=0)
    value, zeta = integrate(density(tree, sources), word)
    assert zeta == 0  # all the trees in these contractions have series–parallel augmented graphs
    return value


def single(momenta):
    pattern = "d" * 4 + "s" * 11
    terms = []
    for tree in trees(3):
        branch = tree.rooted(("d", 0))
        for anchor in range(4):
            rotated = pattern[anchor + 1 :] + pattern[:anchor]
            for colour, leaves in matching_words(branch, rotated):
                mapping = {leaf: (anchor + j + 1) % len(pattern) for j, leaf in enumerate(leaves)}
                mapping["d", 0] = anchor
                binding = tuple(mapping["d", j] for j in range(4))
                output = tuple(mapping["s", j] - 4 for j in tree.outputs)
                p = tuple(momenta[j] for j in output)
                k = scalar(tree, p)
                native = kernel_exact(
                    tree.graph,
                    {v: x for (v, _), x in zip(tree.ga.outputs, p, strict=True)},
                    check=1,
                )
                assert k == native
                factor = tree.weight * colour * wick(tree.ga, 4, binding) * permutation_sign(output)
                terms.append(
                    dict(
                        cone_index=tree.number,
                        binding=binding,
                        output=output,
                        kernel=str(k),
                        factor=str(factor),
                        value=str(k * factor),
                    )
                )
    total = sum(Fraction(row["value"]) for row in terms)
    assert total and len(terms) == 2
    return dict(momenta=momenta, terms=terms, total=str(total))


def cut_integral(inner, outer, cut, spoke, p):
    out, rest = p[: len(outer.outputs)], p[len(outer.outputs) :]
    if not inner.order:
        return scalar(outer, out)

    def inner_at(mu):
        return scalar(inner, rest[:cut] + (mu,) + rest[cut:])

    if not outer.order:
        return inner_at(tuple(x + y for x, y in zip(*out)))
    zero = (0,) * 5
    units = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    constant = inner_at(zero)
    coeffs = {(): constant}
    for i, e in enumerate(units):
        plus = inner_at(e)
        if inner.order == 1:
            coeffs[i,] = plus - constant
        else:
            minus = inner_at(tuple(-x for x in e))
            coeffs[i,] = (plus - minus) / 2
            coeffs[i, i] = (plus + minus) / 2 - constant
    if inner.order == 2:
        for i, j in combinations(range(5), 2):
            both = tuple(a + b for a, b in zip(units[i], units[j]))
            coeffs[i, j] = inner_at(both) - inner_at(units[i]) - inner_at(units[j]) + constant
    test = (2, -1, 3, -3, 1)
    assert inner_at(test) == sum(c * prod(test[i] for i in m) for m, c in coeffs.items())
    edge = outer.spokes[spoke]
    return sum(c * scalar(outer, out, tuple((edge, i) for i in m)) for m, c in coeffs.items() if c)


def ward(momenta):
    pattern = "d" * 4 + "s" * 12
    rows = []
    counts = []
    for order in range(4):
        value = Fraction()
        pairs = 0
        for inner, outer in product(trees(3 - order), trees(order)):
            pairs += 1
            for colour, imap, omap, cut, spoke in assignments(inner, outer, pattern):
                first = tuple(imap["d", j] for j in range(len(inner.spokes)))
                rest = tuple(i for i in range(4) if i not in first)
                second = tuple(
                    cut if j == spoke else len(inner.outputs) + rest.index(omap["d", j])
                    for j in range(len(outer.spokes))
                )
                outputs = tuple(omap["s", j] - 4 for j in outer.outputs) + tuple(
                    imap["s", j] - 4 for j in inner.outputs if j != cut
                )
                sign = (
                    colour
                    * wick(inner.ga, 4, first)
                    * wick(outer.ga, len(inner.outputs) + len(rest), second)
                    * permutation_sign(outputs)
                )
                p = tuple(momenta[i] for i in outputs)
                value += (
                    sign * inner.weight * outer.weight * cut_integral(inner, outer, cut, spoke, p)
                )
        counts.append(pairs)
        rows.append(value)
    assert all(rows) and sum(rows) == 0 and counts == [28, 4, 4, 28]
    return dict(momenta=momenta, pairs=counts, compositions=list(map(str, rows)), total="0")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rng = Random(1053)

    def sources(n):
        return tuple(tuple(rng.randrange(-3, 4) for _ in range(5)) for _ in range(n))

    result = dict(single=single(sources(11)), ward=ward(sources(12)))
    encoded = json.dumps(result, indent=2) + "\n"
    path = HERE / "matrix_cycle.json"
    if args.write:
        path.write_text(encoded)
    elif path.read_text() != encoded:
        raise ValueError("The integrated matrix coefficients differ from their replay.")
    print(result["single"]["total"], result["ward"]["compositions"])
