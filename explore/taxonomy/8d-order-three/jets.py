"""Independent-input jet Ward matrix elements with complete integrations over Q."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod
from random import Random

from compositions import functional, system_row
from controls import physical
from cycle import histories, trees
from kernels import chart, det4, graphs, kernel, value
from rank import replay


@cache
def moment(graph, sources, word):
    if not word:
        return value(kernel(graph), sources)
    powers = Counter((graph.spokes[s], i) for s, i in word)
    return physical(graph, sources, powers)


@cache
def marked_terms(graph, edges):
    return chart(graph).terms(marked_edges=edges)


def inner_polynomial(graph, sources, cut, word):
    """The coefficient at each monomial of the unresolved four-component source."""
    edges = tuple(graph.spokes[s] for s, i in word)
    components = tuple(i for s, i in word)
    answer = Counter()
    units = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))

    @cache
    def linear(b):
        if cut not in b:
            return (((), det4([sources[v] for v in b])),)
        return tuple(
            ((i,), det4([e if v == cut else sources[v] for v in b]))
            for i, e in enumerate(units)
        )

    for (brackets, marks), c in marked_terms(graph, edges).items():
        entries = [((), 1)]
        for b in brackets:
            entries = [(m + n, x * y) for m, x in entries for n, y in linear(b) if y]
        extra = tuple(i for v, i in zip(marks, components, strict=True) if v == cut)
        scale = c * prod(
            sources[v][i] for v, i in zip(marks, components, strict=True) if v != cut
        )
        for m, x in entries:
            answer[tuple(sorted(m + extra))] += x * scale
    return {m: c for m, c in answer.items() if c}


def integral(inner, outer, v, spoke, p, inner_word, outer_word):
    """Integrate the inner cut source at the attached outer spoke."""
    sources = p[: len(outer.outputs)]
    rest = p[len(outer.outputs) :]
    if not outer.order:
        mu = tuple(a + b for a, b in zip(*sources))
        return moment(inner.diagram, rest[:v] + (mu,) + rest[v:], inner_word)
    if inner.order:
        poly = inner_polynomial(
            inner.diagram, rest[:v] + (None,) + rest[v:], v, inner_word
        )
    else:
        # Each derivative on the classical input acts on both outgoing letters.
        poly = Counter()
        for mask in product((False, True), repeat=len(inner_word)):
            marked = tuple(i for (_, i), in_spoke in zip(inner_word, mask) if in_spoke)
            factor = prod(
                rest[0][i] for (_, i), in_spoke in zip(inner_word, mask) if not in_spoke
            )
            poly[tuple(sorted(marked))] += factor
    return sum(
        c
        * moment(
            outer.diagram,
            sources,
            tuple(sorted(outer_word + tuple((spoke, i) for i in m))),
        )
        for m, c in poly.items()
    )


def jet_row(n, pattern, jets, p):
    ids = tuple(k for k, i in jets)
    values = {}
    for a in range(n + 1):
        for inner, outer in product(trees(n - a), trees(a)):
            _, terms = histories(inner, outer, pattern, 2 * n + 2, ids)
            total = Fraction(0)
            for (v, j, mapping, binding), c in terms.items():
                words = {
                    side: tuple(
                        sorted(
                            (s, i)
                            for (which, s), (_, i) in zip(binding, jets, strict=True)
                            if which == side
                        )
                    )
                    for side in ("i", "o")
                }
                total += c * integral(
                    inner,
                    outer,
                    v,
                    j,
                    tuple(p[k] for k in mapping),
                    words["i"],
                    words["o"],
                )
            values[outer.name + "|" + inner.name] = total / (2 if a in (0, n) else 1)
    _, _, residual = system_row(n, values)
    assert not residual and any(values.values())
    return dict(
        pattern=pattern,
        momenta=p,
        jets=jets,
        residual=str(residual),
        compositions={k: str(v) for k, v in values.items()},
    )


def certificate():
    from sympy import Matrix

    rng = Random(735)
    lower, rhs = [], []
    for _ in range(3):
        p = tuple(tuple(rng.randrange(-4, 5) for i in range(4)) for j in range(7))
        values, _ = functional(2, "dssdssdsss", 6, p)
        row, target, residual = system_row(2, values)
        assert not residual
        lower.append(row)
        rhs.append(target)
    m = Matrix(lower)
    assert m.det() and list(m.inv() * Matrix(rhs)) == [
        Fraction(-1, 2),
        -1,
        Fraction(-1, 6),
    ]
    numeric = []
    for n, pattern, word in (
        (2, "dddsssssss", ((0, 2), (1, 3))),
        (3, "ddddsssssssss", ((0, 0), (2, 1))),
        (3, "ddddsssssssss", ((0, 1), (0, 3), (3, 2))),
    ):
        p = tuple(
            tuple(rng.randrange(-3, 4) for i in range(4)) for j in range(2 * n + 3)
        )
        numeric.append(jet_row(n, pattern, word, p))
    native = {}
    for number, g in enumerate(graphs(3), 1):
        p = tuple(tuple(rng.randrange(-3, 4) for i in range(4)) for v in g.outputs)
        # Each diagram gets a separate exact integral with a marked original spoke.
        spoke = g.spokes[number % len(g.spokes)]
        i = number % 4
        calculated = value(chart(g).terms(spoke, 1), p, (i,))
        direct = physical(g, p, {(spoke, i): 1})
        assert calculated == direct
        native[g.name] = dict(spoke_edge=spoke, component=i, integral=str(direct))
    return dict(
        order_two_matrix=[[str(x) for x in row] for row in lower],
        order_two_rhs=list(map(str, rhs)),
        order_two_determinant=str(m.det()),
        seed=735,
        jets=numeric,
        original_moments=native,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = certificate()
    replay("jets.json", data, args.write)
    print(
        "rank-three lower system, twelve marked three-loop integrals and all three jet Ward rows"
    )
