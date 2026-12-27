"""Exact volume-chart checks on the four- and six-loop graph archives."""

import json
import sys
from collections import Counter
from itertools import pairwise
from math import comb
from pathlib import Path

from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from planar_rank import census, det, readouts, repo


def directed_chart(edges, currents, source, unit, loops):
    """Recover a split chart and a directed search tree independently."""
    assert all(currents)
    n = 2 * loops + 2
    arcs = [
        (a, b) if v > 0 else (b, a) for (a, b), v in zip(edges, currents, strict=True)
    ]
    targets = [[] for _ in range(n)]
    for edge, (i, j) in enumerate(arcs):
        targets[i].append((edge, j))
    seen, tree, order = set(), set(), []

    def visit(i):
        seen.add(i)
        for e, j in targets[i]:
            if j not in seen:
                tree.add(e)
                visit(j)
        order.append(i)

    visit(source)
    assert len(tree) == n - 1 and len(order) == n
    pos = {i: k for k, i in enumerate(reversed(order))}
    spans = [pos[j] - pos[i] for i, j in arcs]
    assert min(spans) >= 1
    assert (
        sum(d * abs(x) for d, x in zip(spans, currents, strict=True)) <= (n - 1) * unit
    )
    chords = set(range(len(arcs))) - tree
    assert len(chords) == loops
    # The unit-triangular tree reconstruction also works with two terminals.
    terminal = {}
    last = None
    selected = []
    for i in order:
        if not targets[i]:
            terminal[i] = {i}
            continue
        assert len(targets[i]) <= 2
        terminal[i] = set().union(*(terminal[j] for _, j in targets[i]))
        if len(terminal[i]) == 2 and last is None:
            last = i
            assert len(targets[i]) == 2
            assert all(len(terminal[j]) == 1 for _, j in targets[i])
        elif len(targets[i]) == 2:
            selected.append(targets[i][0][0])
    assert len(selected) == loops
    incidence = fmpz_mat(n - 1, n - 1)
    for j, e in enumerate(sorted(set(range(len(arcs))) - set(selected))):
        for s, i in zip((1, -1), arcs[e], strict=True):
            if i != n - 1:
                incidence[i, j] = s
    assert abs(incidence.det()) == 1
    return len(terminal[source])


def archive(loops, path):
    n = 2 * loops + 2
    trials = Counter()
    graphs = json.loads(path.read_text())
    for i, g in enumerate(graphs):
        edges = [e for chain in g["chains"] for e in pairwise(chain)]
        # A zero edge current can occur at special lengths. Try another
        # positive conductance vector to exercise both orientations.
        for offset in range(1, 12):
            weights = [
                1 + (43 * k * k + (113 + offset * 67) * k + 41 * i + offset * 23) % 1009
                for k in range(len(edges))
            ]
            flags, _, rows, d = readouts(g["chains"], n, weights)

            def flow(t, rows=rows):
                return [(7 * y - 2 * t * x, 7 * z - t * x) for x, y, z in rows]

            if all(x * y for x, y in flow(2)[4::2]):
                break
        else:
            raise AssertionError((loops, i))
        curr = flow(2)
        for axis in (0, 1):
            # Rows list inward flags at the earlier end of each stored edge.
            signed = [-v[axis] for v in curr[4::2]]
            terminal = directed_chart(edges, signed, n - 3 + axis, 7 * d, loops)
            trials[terminal] += 1

        def areas(t, flow=flow, flags=flags):
            f = flow(t)
            return [det(f[j], f[k]) for j, k, _ in flags]

        base = areas(0)
        diff = [x - y for x, y in zip(areas(1), base, strict=True)]
        unit = (7 * d) ** 2
        assert areas(2) == [a + 2 * b for a, b in zip(base, diff, strict=True)]
        assert base[n - 4] == 0 and sum(map(abs, base)) <= unit
        assert 7 * sum(map(abs, diff)) <= 3 * unit
        assert 7 * abs(diff[n - 4]) <= 2 * unit
        assert 7 * sum(map(abs, areas(2))) <= 9 * unit
    print(
        "loops",
        loops,
        "graphs",
        len(graphs),
        "one terminal",
        trials[1],
        "two terminals",
        trials[2],
    )


def induction():
    assert 384 * 59 * 32 * 576 == 6**3 * 59 * 2**15
    for j in range(1, 101):
        for r in range(1, j + 1):
            for i in (1, 2):
                h = min(r, i)
                assert comb(j, r) * comb(r, h) == comb(j - h, r - h) * comb(j, h)
                assert comb(j, h) <= j**i * comb(r, h)
        for k in range(3 * j, 3 * j + 101):
            m = 2 * k + 1 - 2 * j
            assert 16 * j * j + 27 * m * j <= 32 * m * j
            assert m * (m - 1) + 4 * m * j <= 2 * k * (2 * k + 1)
    print("shifted factorial and area moment inequalities", 100, "orders")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    induction()
    archive(4, repo / "deepen/o3/higher_orders/four-loop-graphs.json")
    archive(6, census / "graphs_10.json")
