"""Matrix multiplication, original ratio integrals, soft sources and spectator histories."""

from fractions import Fraction
from functools import cache
from itertools import permutations
import json
from pathlib import Path
from random import Random
from types import SimpleNamespace

import numpy as np
import sympy as sp

from colours import Op, apply_op, assignments, histories, trees
from comp import colour_values, su2
from order_five import momenta
from path_integral import determinant, path_integral, path_order
from htk import Graph, SPReduction, brute
from htk.conventions import S2_kernel
from matrix_unit_channel import bracket


def matrix_units(n):
    pattern = "d" * (n + 1) + "s" * (n + 3)
    size = len(pattern)
    units = [{(j, (j + 1) % size): 1} for j in range(size)]

    def matrix(branch, mapping):
        if branch[0] == "bracket":
            return bracket(matrix(branch[1], mapping), matrix(branch[2], mapping))
        return units[mapping[branch]]

    checks = matches = 0
    for a in range(n + 1):
        for inner in trees(n - a):
            for outer in trees(a):
                predicted = {}
                for c, im, om, v, j in assignments(inner, outer, pattern):
                    key = (
                        v,
                        j,
                        *[idx for m in (im, om) for _, idx in sorted(m.items())],
                    )
                    assert key not in predicted
                    predicted[key] = c
                for v in inner.outputs:
                    for j in range(len(outer.spokes)):
                        left = sorted(inner.parents.keys() - {("s", v)})
                        right = sorted(outer.parents.keys() - {("d", j)})
                        for ins in permutations(range(n + 1)):
                            for outs in permutations(range(n + 1, size)):
                                streams = {"s": iter(outs), "d": iter(ins)}
                                im, om = (
                                    {leaf: next(streams[leaf[0]]) for leaf in order}
                                    for order in (left, right)
                                )
                                first = matrix(inner.rooted(("s", v)), im)
                                second = matrix(outer.rooted(("d", j)), om)
                                trace = sum(
                                    c * second.get((k, i), 0)
                                    for (i, k), c in first.items()
                                )
                                key = (v, j, *im.values(), *om.values())
                                assert trace == predicted.get(key, 0)
                                checks += 1
                                matches += bool(trace)
    return checks, matches


@cache
def reduction(tree):
    return SPReduction(Graph(2 * tree.order + 2, tree.edges))


def native(tree, sources, insertion=None):
    return S2_kernel(
        reduction(tree).kernel(
            dict(zip(tree.outputs, sources)), insertion=insertion, check=1
        ),
        tree.order,
    )


def native_kernels():
    symbols = sp.symbols("h0 h1 h2")
    count = 0
    for a in range(3):
        for inner in trees(2 - a):
            for outer in trees(a):
                terms, _ = histories(
                    inner, outer, "dddsssss", ("g1", "g2", "b"), momenta(2)
                )
                for key in terms:
                    if inner.order and outer.order:
                        src = tuple(
                            symbols if v is None else v for v in key.inner_sources
                        )
                        polynomial = sp.Poly(native(inner, src), *symbols)

                        def insertion(currents):
                            p = currents[outer.spokes[key.spoke]]
                            return sum(
                                c * sp.prod(z**d for z, d in zip(p, k))
                                for k, c in polynomial.terms()
                            )

                        direct = native(outer, key.outer_sources, insertion)
                        reduced = path_integral(
                            outer,
                            key.outer_sources,
                            key.spoke,
                            path_integral(inner, key.inner_sources),
                        )
                    else:
                        g, lam = (
                            (inner, key.inner_sources)
                            if inner.order
                            else (outer, key.outer_sources)
                        )
                        direct = native(g, lam)
                        reduced = path_integral(g, lam)
                    assert Fraction(str(reduced)) == direct
                    count += 1
    g = trees(3)[4]
    src = momenta(3)[:5]
    order = sorted(range(4), key=path_order(g)[1].__getitem__)

    def affine(currents):
        p = [currents[g.spokes[j]] for j in order]
        return determinant(*(tuple(x - y for x, y in zip(row, p[0])) for row in p[1:]))

    assert Fraction(str(path_integral(g, src, alternating_spokes=order))) == native(
        g, src, affine
    )
    old = Path(__file__).resolve().parents[3] / "six-d-Q3/five_loop_periods.jsonl"
    record = json.loads(old.read_text().splitlines()[27])
    g = trees(5)[27]
    src = tuple(tuple(record["momenta"][str(v)]) for v in g.outputs)
    assert record["number"] == 28 and Fraction(record["wick_weight"]) == g.kappa
    assert str(path_integral(g, src)) == record["value"]
    return count


def soft_sources():
    rng = Random(1441)
    count = 0
    for n in range(1, 5):
        for tree in trees(n):
            g = Graph(2 * n + 2, tree.edges)
            times = [rng.randrange(1, 17) for _ in tree.edges]
            for _ in range(20):
                source = {
                    v: tuple(rng.randrange(-4, 5) for _ in range(3))
                    for v in tree.outputs
                }
                if brute.density(g, times, source).rational():
                    break
            else:
                raise AssertionError("A nonzero generic control was required.")
            for v in tree.outputs:
                lam = {**source, v: (0, 0, 0)}
                first, second = [i for i, e in enumerate(tree.edges) if v in e]
                shifted = times.copy()
                delta = Fraction(times[second], 3)
                shifted[first] += delta
                shifted[second] -= delta
                assert brute.currents(g, times, lam) == brute.currents(g, shifted, lam)
                assert brute.density(g, times, lam).rational() == 0
                count += 1
    return count


def spectators():
    total = 0
    for a in range(5):
        b = 4 - a
        inner, outer = trees(b)[0], trees(a)[0]
        op, other = Op(inner if b else None, "i"), Op(outer if a else None, "o")
        observ = tuple((("O", k), ty) for k, ty in enumerate("bbbbc"))
        originals = [tag for tag, _ in observ[:-1]]
        count = 0
        for first in permutations(originals, op.nin):
            middle = apply_op(op, observ, first)
            if not middle:
                continue
            possible = [tag for tag, _ in middle[0][1] if tag != ("O", 4)]
            for second in permutations(possible, other.nin):
                if set(originals) - set(first) - set(second):
                    continue
                slots = (
                    other.outtags()
                    + [t for t in op.outtags() if t not in second]
                    + [("O", 4)]
                )
                value = 0
                for s, m in middle:
                    for t, final in apply_op(other, m, second):
                        if all(ty == "c" for _, ty in final):
                            order = [slots.index(tag) for tag, _ in final]
                            value += (
                                s
                                * t
                                * (-1)
                                ** sum(
                                    x > y
                                    for k, x in enumerate(order)
                                    for y in order[k + 1 :]
                                )
                            )
                assert value == 0
                count += 1
        total += count * len(trees(a)) * len(trees(b))
    x, y, z = np.eye(3, dtype=np.int64)
    test = SimpleNamespace(F=1, Af=np.array([[y, z, y, x + 2 * y]], dtype=np.float64))
    first, second = Op(None, "i"), Op(None, "o")
    original, spectator = ("O", 0), ("O", 1)
    slots = [*second.outtags(), ("i", 2), spectator]
    for scale in (0, 1, 2):
        color = colour_values(
            (first, second),
            ((original,), (("i", 1),)),
            {original: z, spectator: scale * x},
            slots,
            [np.array([k]) for k in range(4)],
            test,
            su2()[1],
        )
        assert color.item() == scale
    return total


if __name__ == "__main__":
    print(
        "Direct ordered matrix traces (tested, nonzero)",
        matrix_units(1),
        matrix_units(2),
        flush=True,
    )
    print("Native order-two composition integrals", native_kernels(), flush=True)
    print("Zero-source current and density checks", soft_sources(), flush=True)
    print("Zero coefficients of the original c spectator", spectators(), flush=True)
