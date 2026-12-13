"""Recover every nonzero placement sign from the original cubic operations."""

from itertools import permutations, product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [
    str(ROOT / "code"),
    str(ROOT / "explore/physics/6d-nilpotency/matrix_cycle"),
]
from colours import trees, component
from path_integral import path_order
from su2_soft import bracket, parity


def flow(tree, anchor, special):
    def descend(term):
        if term[0] == "bracket":
            return bracket(descend(term[1]), descend(term[2]))
        return 1 if term == special else 3

    return descend(tree.rooted(anchor))


def orientations(tree):
    if not tree.order:
        return [((0,), (1, 2), 1), ((0,), (2, 1), 1)]
    try:
        outputs, spokes, sign = path_order(tree)
    except ValueError:
        return []
    d = tuple(sorted(range(len(spokes)), key=spokes.__getitem__))
    s = tuple(tree.outputs[i] for i in outputs)
    return [(d, s, sign), (d[::-1], s[::-1], (-1) ** tree.order * sign)]


def placements(tree, side, rev):
    for d, s, f in orientations(tree):
        if side == "i":
            # inner bridge is an output
            bridge = s[0] if rev else s[-1]
            special = ("s", s[-1]) if rev else ("d", d[0])
        else:
            # outer bridge is an input
            if rev and not tree.order:
                continue
            bridge = d[0]
            special = ("d", d[-1]) if rev else ("s", s[-1])
        yield d, s, f, bridge, special


def factors():
    inputs = tuple((("O", i), ty) for i, ty in enumerate(("b",) * 4 + ("g1", "g2")))
    signs = []
    coverage = 0
    for b in range(6):
        for inner, outer in product(trees(b), trees(5 - b)):
            row = []
            for rev in (False, True):
                cases = {}
                for (di, si, fi, v, spec_i), (do, so, fo, j, spec_o) in product(
                    placements(inner, "i", rev), placements(outer, "o", rev)
                ):
                    col = flow(inner, ("s", v), spec_i) * flow(outer, ("d", j), spec_o)
                    assert col in (4, -4)
                    col = col // 4
                    assert (v, j, spec_i, spec_o) not in cases
                    cases[v, j, spec_i, spec_o] = col
                    labels = iter(range(1, 6))
                    waves = iter(range(7))
                    imap, omap = {}, {}
                    for tree, d, s, dd, spec, skip in (
                        (inner, di, si, imap, spec_i, ("s", v)),
                        (outer, do, so, omap, spec_o, ("d", j)),
                    ):
                        for k in d:
                            if skip != ("d", k):
                                dd["d", k] = 0 if spec == ("d", k) else next(labels)
                        for k in s:
                            if skip != ("s", k):
                                dd["s", k] = 7 if spec == ("s", k) else next(waves)
                    base = None
                    for perm in permutations(range(1, 6)):
                        z = component(
                            inner,
                            outer,
                            (0,) + perm,
                            inputs,
                            imap,
                            omap,
                            v,
                            j,
                            range(8),
                        )
                        if base is None:
                            base = z
                        assert z == parity(perm) * base, (b, rev, perm, z, base)
                    row.append((rev, fi * fo * col * inner.kappa * outer.kappa * base))
                # Check all placements directly, including branched trees.
                for v, j in product(inner.outputs, range(outer.order + 1)):
                    special_i = (
                        [("s", s) for s in inner.outputs if s != v]
                        if rev
                        else [("d", d) for d in range(inner.order + 1)]
                    )
                    special_o = (
                        [("d", d) for d in range(outer.order + 1) if d != j]
                        if rev
                        else [("s", s) for s in outer.outputs]
                    )
                    for zi, zo in product(special_i, special_o):
                        col = flow(inner, ("s", v), zi) * flow(outer, ("d", j), zo)
                        assert col == 4 * cases.get((v, j, zi, zo), 0)
                        coverage += 1
            signs.append(
                dict(
                    inner=b,
                    pair=outer.name + "|" + inner.name,
                    factors=[
                        str(sum(w for t, w in row if t == r)) for r in (False, True)
                    ],
                    placements=len(row),
                )
            )
    assert len(signs) == 148
    return signs, coverage


if __name__ == "__main__":
    signs, count = factors()
    print(count, [i for i in signs if i["placements"]])
