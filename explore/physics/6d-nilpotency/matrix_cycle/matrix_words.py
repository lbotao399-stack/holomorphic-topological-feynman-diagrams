"""Ordered commutator expansions on a directed cycle of distinct matrix units."""

from functools import cache


class OrderedTree:
    def __init__(self, ga):
        """Read the cyclic order of the three legs from a labelled Wick graph."""
        self.ga = ga
        self.spokes = tuple(ga.spokes)
        self.outputs = tuple(range(len(ga.outputs)))
        self.legs, self.parents = {}, {}
        for v, ordered in ga.legs.items():
            row = []
            for item in ordered:
                if item[0] == "out":
                    leaf = ("s", ga.outputs.index(item[1:]))
                elif item[1] in self.spokes:
                    leaf = ("d", self.spokes.index(item[1]))
                else:
                    u, w = ga.edges[item[1]]
                    leaf = ("v", w if u == v else u)
                if leaf[0] != "v":
                    self.parents[leaf] = v
                row.append(leaf)
            self.legs[v] = tuple(row)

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
