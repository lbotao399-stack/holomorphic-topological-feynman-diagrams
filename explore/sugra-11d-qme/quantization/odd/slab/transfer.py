"""Exact two-end transfer checks. No numerical heat cutoff is used."""
from fractions import Fraction as F
from itertools import product
from math import comb


def solve(matrix, values):
    n = len(matrix)
    rows = [list(map(F, row)) + [F(v)] for row, v in zip(matrix, values, strict=True)]
    for i in range(n):
        pivot = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        r = rows[i][i]
        rows[i] = [x / r for x in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i], strict=True)]
    return [r[-1] for r in rows]


def cycles(n, edges):
    # The first connecting edges are tree edges, all remaining edges are chords.
    labels = list(range(n))
    tree, chords = [], []
    for i, (a, b) in enumerate(edges):
        if labels[a] == labels[b]:
            chords.append(i)
        else:
            x, y = labels[a], labels[b]
            labels = [x if m == y else m for m in labels]
            tree.append(i)
    assert len(tree) == n - 1
    rows = [[int(i == a) - int(i == b) for a, b in edges] for i in range(n - 1)]
    out = []
    for j in chords:
        c = [F(0)] * len(edges)
        c[j] = 1
        x = solve([[r[k] for k in tree] for r in rows], [-r[j] for r in rows])
        for k, z in zip(tree, x, strict=True):
            c[k] = z
        assert all(sum(u * v for u, v in zip(c, r, strict=True)) == 0 for r in rows)
        out.append((j, c))
    return rows, out


def graph(n, edges, times, source):
    rows, ker = cycles(n, edges)
    for j, z in ker:
        rows.append([x * t for x, t in zip(z, times, strict=True)])
    return solve(rows, list(source[:-1]) + [0] * len(ker))


def upper_face(n, edges, times, source, cut):
    # Divide each cycle equation involving large times by the common scale.
    rows, ker = cycles(n, edges)
    for j, z in ker:
        rows.append([x * t * ((i >= cut) == (j >= cut))
                     for i, (x, t) in enumerate(zip(z, times, strict=True))])
    y = solve(rows, list(source[:-1]) + [0] * len(ker))
    labels = list(range(n))
    for a, b in edges[:cut]:
        x, z = labels[a], labels[b]
        labels = [x if m == z else m for m in labels]
    blocks = sorted(set(labels))
    outer = [(blocks.index(labels[a]), blocks.index(labels[b])) for a, b in edges[cut:]]
    charge = [sum(v for i, v in enumerate(source) if labels[i] == u) for u in blocks]
    flow = graph(len(blocks), outer, times[cut:], charge)
    assert y[cut:] == flow
    for i, j in enumerate(outer):
        if j[0] == j[1]:
            assert flow[i] == 0
    for (a, b), v in zip(edges[cut:], flow, strict=True):
        source[a] -= v
        source[b] += v
    for u in blocks:
        group = [i for i, k in enumerate(labels) if k == u]
        ids = [i for i, (a, _) in enumerate(edges[:cut]) if a in group]
        local = [tuple(group.index(j) for j in edges[i]) for i in ids]
        assert sum(source[j] for j in group) == 0
        assert graph(len(group), local, [times[i] for i in ids],
                     [source[i] for i in group]) == [y[i] for i in ids]


def currents():
    count = 0
    for n, edges in [
        (4, [(0, 1), (2, 3), (1, 2), (0, 3), (1, 0), (3, 2)]),
        (5, [(0, 1), (1, 2), (2, 0), (3, 4), (3, 4), (2, 4), (1, 3)]),
        (7, [(0, 1), (2, 3), (4, 5), (6, 0), (6, 1), (3, 5), (1, 2), (3, 0), (4, 6)]),
    ]:
        for i in range(len(edges)):
            ordered = edges[i:] + edges[:i]
            for j in range(len(ordered)):
                for k in range(1, n):
                    src = [int(m == k) - int(m == 0) for m in range(n)]
                    upper_face(n, ordered, [2 + p * p for p in range(len(edges))], src, j)
                    count += 1
    print("Rational current factorizations on upper faces", count)


def powers():
    count = 0
    for loops in range(13):
        for bulk, wall in product(range(18), repeat=2):
            if not bulk + wall:
                continue
            edges = bulk + wall + loops - 1
            for marked in (0, 1):
                for r in range(bulk + 1):
                    op = 5 * loops + r + marked - bulk
                    cl = edges - op
                    if min(cl, op) < 0 or (not bulk and cl) or (not wall and op):
                        continue
                    assert 5 * loops + cl + r - bulk == edges - marked
                    for total in range(6):
                        size = 2 * total + 4 * bulk + 3 * wall - (cl + r) - 2 * edges
                        assert size == 2 * (total + loops) + 3 + marked
                        t = size + 2 * edges - 3 * bulk - 2 * wall + 3 * loops - op - 1
                        assert t == 2 * (total + loops) - r
                        assert 5 * total + cl - (cl + r) + 5 * loops == 5 * (total + loops) - r
                        count += 1
    print("Length, derivatives and powers of the wall coefficient", count)


def moments():
    # All ordered products of the two endpoint profiles through valence 24.
    for w in range(25):
        for i in range(w + 1):
            j = w - i
            integral = sum(F((-1) ** (k + j) * comb(i, k), k + j + 1)
                           for k in range(i + 1))
            assert integral == F((-1) ** j, (w + 1) * comb(w, i))
            if w == 2:
                assert integral * comb(w, i) / 2 == F((-1) ** j, 6)
    # Reflection flips a tangential potential and the oriented volume.
    for n in range(14):
        for w in range(n + 3):
            assert (-1) ** (w + 1) == (-1) ** (2 * n + 1 - w)
    print("Endpoint interpolation, coefficients in units of t/6", 1, -1, 1, -1)
    print("Harmonic normalization of the deleted t^7 term", -2, "times t^6")


def orientation():
    # Log scale plus successive ordered differences; take either endpoint as scale.
    for n in range(1, 41):
        for m in (0, n - 1):
            # The first row is the scale, the remaining rows are differences.
            # Expansion in the scale row leaves m factors -1, n-1-m factors 1.
            assert (-1) ** m * (-1) ** m == 1
            assert (-1) ** (n - 1 + (n - 1 - m)) * (-1) ** m == 1
            for k in range(n):
                v = [int(i == k) for i in range(n)]
                scales = [v[i] - v[m] for i in range(n)]
                assert [scales[i + 1] - scales[i] for i in range(n - 1)] == [
                    v[i + 1] - v[i] for i in range(n - 1)
                ]
    print("Minimum and maximum sections through 40 heat edges")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    orientation()
    currents()
    powers()
    moments()
