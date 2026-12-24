"""Vector and spinor cutoffs for the twelfth wall identity."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb


def inputs():
    solved = {}
    for n, last in ((10, 16), (11, 14), (12, 14)):
        rows = []
        for m in range(last + 1):
            w = 2 * n + 1 - m
            h = m + 4 - w
            if min(w, h) < 0:
                continue
            assert h + 2 * w == 2 * n + 5
            rows.append((h, w, m, h + 5, 5 * (m - 3)))
        solved[n] = {row[0] for row in rows}
        if n == 12:
            print("vectors forms power ordinary degree weight", rows)
            assert rows[1] == (3, 13, 12, 8, 45)
            assert rows[1][1] <= rows[1][-1] // 5 + 6
            assert (rows[1][1] - rows[1][-1] // 5) % 2 == 0
    # Interior trees, both possible determinant deficits.
    for n in (10, 11):
        step = 12 - n
        counts = range(0, 2 * step + 5, 2) if n == 10 else (0, 4)
        for h in sorted(solved[12]):
            x = [h + 2 - i for i in counts if i <= h + 2]
            assert set(x) <= solved[n]
            print("interior tree", n, h, x)
    # Interior two-loop operation. Exactly eleven ordinary vertices.
    assert 2 * (5 * 2 + 1) - (6 * 2 + 1) == 9
    return {n: max(solved[n]) + 2 for n in (10, 11)}


def backgrounds(n):
    # All distributions of positive determinant cost over ordinary vertices.
    # Each pair gives (determinant, wall flag), with repetitions allowed.
    if not n:
        yield ()
        return
    items = [(i, z) for i in range(1, n + 1) for z in (0, 1) if not (i == z == 1)]
    for size in range(1, n + 1):
        for bg in combinations_with_replacement(items, size):
            if sum(i for i, _ in bg) == n:
                yield bg


def lower(outstanding):
    for n, x in sorted(outstanding.items()):
        for loops in range(13 - n):
            options = []
            for bg in backgrounds(12 - n - loops):
                positive = sum(not wall for _, wall in bg)
                if loops == 0:
                    if not positive:
                        options.append(x)
                    continue
                for b in range(1 + positive, 5 * loops + 2):
                    # The bulk-induced subgraph has at most l independent cycles.
                    j = b - 1 + loops
                    options.append(x + 2 * (b - 1 - positive) - j)
            assert not options or min(options) > 9
            print("lower bulk at wall", n, loops, min(options, default="absent"))


def wall():
    # Number of vectors lost by an insertion at the wall. For given b and l,
    # at most b+l closed edges can touch the mark or another bulk vertex.
    for step in (1, 2, 3):
        row = []
        for loops in range(step + 1):
            losses = []
            for bg in backgrounds(step - loops):
                positive = sum(not wall for _, wall in bg)
                if not loops:
                    # A star can consume exactly one vector of the insertion.
                    if positive <= 1:
                        losses.append(positive)
                    continue
                for b in range(positive, 5 * loops + 2):
                    j = b if b < 5 else b + loops
                    if not positive:
                        # Every bulk vertex has just one potential.
                        j = min(j, b)
                    losses.append(j - 2 * (b - positive))
            row.append(max(losses))
        print("wall derivative", step, "loss by loop count", row)
        assert row == {1: [1, 0], 2: [1, 1, 0], 3: [1, 2, 1, 0]}[step]
    for loops in (1, 2, 3):
        # All-open graphs with no positive background and a single mark.
        # r trivalent ordinary vertices, t bivalent ones, d flags on the mark.
        cases = []
        for d in range(2, 2 * loops + 1):
            r = 2 * loops - d
            t = 4 * loops + 2 - 1 - r
            assert d + 3 * r + 2 * t == 2 * (5 * loops + 1)
            if loops > 1 and r == 0:
                continue
            cases.append((d, r, t))
        assert max(d - d % 2 for d, _, _ in cases) == (2, 2, 4)[loops - 1]
        print("open loops", loops, "mark trivalent bivalent", cases)


def projections():
    for k in (14, 13, 12, 11):
        coefficients = []
        for w in range(k, 15):
            x = 29 - 2 * w
            assert x + 2 * (w - k) == 29 - 2 * k
            assert x + 2 * w - 4 == 25
            coefficients.append(str(comb(w, k) * Fraction(-1, 2) ** (w - k)))
        print("metric factors", k, "coefficients", coefficients)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    lower(inputs())
    wall()
    projections()
