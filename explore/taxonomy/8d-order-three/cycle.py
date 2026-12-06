"""Single-trace matrix-cycle functionals with four even input letters on C^4."""

from collections import Counter
from fractions import Fraction
from functools import cache
import sys

from kernels import ROOT, graphs, sign
from wick import GraphAlg

sys.path.append(str(ROOT / "explore/physics/6d-nilpotency/matrix_cycle"))
from matrix_words import OrderedTree, assignments


class ColourTree(OrderedTree):
    def __init__(self, diagram):
        self.diagram, self.order, self.name = diagram, diagram.order, diagram.name
        g = diagram.graph
        self.ga = GraphAlg(g.root, g.edges)
        self.spokes = diagram.spokes
        self.outputs = tuple(range(len(self.ga.outputs)))
        self.legs, self.parents = {}, {}
        for v, ordered in self.ga.legs.items():
            row = []
            for item in ordered:
                if item[0] == "out":
                    leaf = ("s", self.ga.outputs.index(item[1:]))
                elif item[1] in self.spokes:
                    leaf = ("d", self.spokes.index(item[1]))
                else:
                    a, b = g.edges[item[1]]
                    leaf = ("v", b if a == v else a)
                if leaf[0] != "v":
                    self.parents[leaf] = v
                row.append(leaf)
            self.legs[v] = tuple(row)

    @cache
    def parity_data(self, even_leaf):
        """Each cubic vertex has one gamma, on its leg facing the unique external gamma."""
        queue = [(self.parents[even_leaf], even_leaf)]
        edge_par, output_par = {}, {}
        vertex_sign = 1
        while queue:
            v, parent = queue.pop()
            vertex_sign *= (-1) ** self.legs[v].index(parent)
            for leaf, item in zip(self.legs[v], self.ga.legs[v], strict=True):
                q = int(leaf != parent)
                if item[0] == "out":
                    output_par[item[1:]] = q
                else:
                    edge_par[item[1], v] = q
                if leaf[0] == "v" and q:
                    queue.append((leaf[1], ("v", v)))
        return vertex_sign, edge_par, output_par

    @cache
    def component_sign(self, even_leaf, word, positions):
        vertex, edges, outputs = self.parity_data(even_leaf)
        return vertex * self.ga.sign(edges, outputs, word, positions)


@cache
def trees(order):
    return tuple(ColourTree(g) for g in graphs(order))


@cache
def histories(inner, outer, pattern, gamma, jet_inputs=()):
    """Map the kinematic arguments to their signed integer multiplicities."""
    inputs = tuple(i for i, ch in enumerate(pattern) if ch == "d")
    outputs = tuple(i for i, ch in enumerate(pattern) if ch == "s")
    # A negative label marks the bulk gamma on the spoke of an original ghost.
    gamma_pos = outputs[gamma] if gamma >= 0 else inputs[~gamma]
    input_parities = tuple(int(pos == gamma_pos) for pos in inputs)
    result = Counter()
    count = 0
    for color, imap, omap, v, j in assignments(inner, outer, pattern):
        first = tuple(imap["d", k] for k in range(len(inner.spokes)))
        inner_leaf = next((x for x, pos in imap.items() if pos == gamma_pos), ("s", v))
        outer_leaf = next((x for x, pos in omap.items() if pos == gamma_pos), ("d", j))
        first_sign = inner.component_sign(inner_leaf, input_parities,
                                          tuple(inputs.index(pos) for pos in first))
        remaining = tuple(pos for pos in inputs if pos not in first)
        middle = (tuple(int(("s", u) != inner_leaf) for u in inner.outputs)
                  + tuple(int(pos == gamma_pos) for pos in remaining))
        second = tuple(v if k == j else len(inner.outputs) + remaining.index(omap["d", k])
                       for k in range(len(outer.spokes)))
        second_sign = outer.component_sign(outer_leaf, middle, second)
        final = (tuple(omap["s", u] for u in outer.outputs)
                 + tuple(imap["s", u] for u in inner.outputs if u != v))
        ext_sign = sign(tuple(pos for pos in final if pos != gamma_pos))
        mapping = tuple(outputs.index(pos) for pos in final)
        key = (v, j, mapping)
        if jet_inputs:
            bindings = {pos: (side, leaf[1]) for side, slots in (("i", imap), ("o", omap))
                        for leaf, pos in slots.items() if leaf[0] == "d"}
            key += (tuple(bindings[inputs[k]] for k in jet_inputs),)
        result[key] += color * first_sign * second_sign * ext_sign
        count += 1
    return count, {k: v for k, v in result.items() if v}


def kappa(tree):
    if tree.order == 0:
        return Fraction(1)
    return Fraction(1 if tree.order == 1 else -1, tree.diagram.aut)
