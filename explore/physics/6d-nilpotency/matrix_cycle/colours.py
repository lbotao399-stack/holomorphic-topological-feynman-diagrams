"""Ordered cubic color trees on one cycle of distinct matrix units."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from comp import Op, apply_op
from rooted_trees import graphs
from wick_weights import automorphisms, wick_sign


class CubicTree:
    def __init__(self, order, number, edges):
        self.order = order
        self.name = f"G{order}.{number}" if order else "Q0"
        self.edges = tuple(map(tuple, edges))
        if order == 0:
            self.spokes, self.outputs, self.kappa = (0,), (1, 2), Fraction(1)
            self.legs = {0: (("d", 0), ("s", 1), ("s", 2))}
        else:
            root = 2 * order + 1
            self.spokes = tuple(j for j, edge in enumerate(edges) if root in edge)
            self.outputs = tuple(
                v for v in range(root) if sum(v in e for e in edges) == 2
            )
            self.kappa = Fraction(wick_sign(edges, root), automorphisms(edges, root))
            self.legs = {}
            for v in range(root):
                incoming, outgoing = [], []
                for j, (tail, head) in enumerate(edges):
                    if v not in (tail, head):
                        continue
                    other = head if tail == v else tail
                    leg = ("d", self.spokes.index(j)) if other == root else ("v", other)
                    (outgoing if v == tail else incoming).append(leg)
                output = [("s", v)] if v in self.outputs else []
                self.legs[v] = tuple(incoming + output + outgoing)
        self.parents = {
            leaf: v for v, legs in self.legs.items() for leaf in legs if leaf[0] != "v"
        }

    @cache
    def rooted(self, leaf):
        def children(v, parent):
            if v[0] != "v":
                return v
            legs = self.legs[v[1]]
            i = legs.index(parent)
            return (
                "bracket",
                children(legs[(i + 1) % 3], v),
                children(legs[(i + 2) % 3], v),
            )

        return children(("v", self.parents[leaf]), leaf)


@cache
def trees(order):
    if order == 0:
        return (CubicTree(0, 0, []),)
    return tuple(CubicTree(order, i, e) for i, e in enumerate(graphs(order), 1))


@cache
def leaf_count(tree):
    return leaf_count(tree[1]) + leaf_count(tree[2]) if tree[0] == "bracket" else 1


@cache
def matching_words(tree, pattern):
    """Terms of this nested matrix commutator in the requested input/output order."""
    if tree[0] != "bracket":
        return ((1, (tree,)),) if pattern == tree[0] else ()
    words = []
    for first, second, sign in ((tree[1], tree[2], 1), (tree[2], tree[1], -1)):
        cut = leaf_count(first)
        for a, left in matching_words(first, pattern[:cut]):
            for b, right in matching_words(second, pattern[cut:]):
                words.append((sign * a * b, left + right))
    return tuple(words)


def assignments(inner, outer, pattern):
    size = len(pattern)
    width = len(inner.spokes) + len(inner.outputs) - 1
    for v in inner.outputs:
        for j in range(len(outer.spokes)):
            left, right = inner.rooted(("s", v)), outer.rooted(("d", j))
            for start in range(size):
                rotated = pattern[start:] + pattern[:start]
                for a, first in matching_words(left, rotated[:width]):
                    for b, second in matching_words(right, rotated[width:]):
                        imap = {x: (start + k) % size for k, x in enumerate(first)}
                        omap = {
                            x: (start + width + k) % size for k, x in enumerate(second)
                        }
                        yield a * b, imap, omap, v, j


def component(
    inner, outer, input_indices, observable, imap, omap, v, j, output_indices
):
    first = tuple(("O", input_indices[imap["d", k]]) for k in range(len(inner.spokes)))
    second = tuple(
        ("i", v) if k == j else ("O", input_indices[omap["d", k]])
        for k in range(len(outer.spokes))
    )
    output_id = {
        (prefix, leg[1]): output_indices[index]
        for prefix, mapping in (("i", imap), ("o", omap))
        for leg, index in mapping.items()
        if leg[0] == "s"
    }
    io, oo = (
        Op(inner if inner.order else None, "i"),
        Op(outer if outer.order else None, "o"),
    )
    value = Fraction(0)
    for s, middle in apply_op(io, observable, first):
        for t, final in apply_op(oo, middle, second):
            if any(ty != "c" for _, ty in final):
                continue
            order = [output_id[tag] for tag, _ in final]
            sign = (-1) ** sum(
                a > b for k, a in enumerate(order) for b in order[k + 1 :]
            )
            value += s * t * sign
    return value


@dataclass(frozen=True)
class Integral:
    # The missing inner source is the current of the indicated outer spoke.
    inner_sources: tuple
    outer_sources: tuple
    spoke: int


def histories(inner, outer, pattern, input_types, momenta):
    ins = {p: i for i, p in enumerate(j for j, ch in enumerate(pattern) if ch == "d")}
    out = {p: i for i, p in enumerate(j for j, ch in enumerate(pattern) if ch == "s")}
    assert len(ins) == len(input_types) == inner.order + outer.order + 1
    assert len(out) == len(momenta) == inner.order + outer.order + 3
    inputs = tuple((("O", i), ty) for i, ty in enumerate(input_types))
    terms, count = Counter(), 0
    for color, imap, omap, v, j in assignments(inner, outer, pattern):
        c = component(inner, outer, ins, inputs, imap, omap, v, j, out)
        if not c:
            continue
        count += 1
        lam = tuple(momenta[out[omap["s", w]]] for w in outer.outputs)
        if inner.order == 0:
            key = Integral((), lam, -1)
        else:
            source = None if outer.order else tuple(map(sum, zip(*lam)))
            mu = tuple(
                source if w == v else momenta[out[imap["s", w]]] for w in inner.outputs
            )
            key = Integral(mu, lam if outer.order else (), j if outer.order else -1)
        terms[key] += color * c
    return {key: c for key, c in terms.items() if c}, count
