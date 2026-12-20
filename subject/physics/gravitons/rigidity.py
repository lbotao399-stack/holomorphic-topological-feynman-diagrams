"""Odd-coordinate minors of N=4 graviton products. Standard library only."""

import json
from collections import Counter
from itertools import combinations, product
from pathlib import Path


def det(matrix):
    # Integer Bareiss elimination. No modular test, randomness or tolerance.
    a = [list(row) for row in matrix]
    n = len(a)
    assert n and all(len(row) == n for row in a)
    prev = sgn = 1
    for j in range(n - 1):
        if a[j][j] == 0:
            i = next((i for i in range(j + 1, n) if a[i][j]), None)
            if i is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sgn *= -1
        pivot = a[j][j]
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                v = a[i][k] * pivot - a[i][j] * a[j][k]
                a[i][k], rem = divmod(v, prev)
                assert not rem
        prev = pivot
    return sgn * a[-1][-1]


def polarized(i, route):
    x = i + 1
    return x, x ** (3 + route) + (route + 1) * x * x


def contact_matrix(points, edges):
    # theta_i reduced modulo (x_i,y_i,1). Last gauge condition fixes
    # the first coordinate of theta_1, using x_0 != x_1.
    rows = []
    for i, j in edges:
        row = [0] * (2 * len(points))
        x, y = points[i]
        u, v = points[j]
        row[2 * i : 2 * i + 2] = y - v, u - x
        row[2 * j : 2 * j + 2] = v - y, x - u
        rows.append(row[3:])
    return rows


def joint_minor(points):
    # Single surviving interaction triple after all internal deltas.
    # The two spoke rows have wedge d/dtheta_(x,y,1) of the odd delta.
    rows = []
    m = len(points)
    for i, (x, y) in enumerate(points):
        for j, w in enumerate((x, y)):
            row = [0] * (2 * m + 3)
            row[j] = 1
            row[2] = -w
            row[3 + 2 * i + j] = -1
            rows.append(row[:3] + row[6:])
    return det(rows)


def test_atlas():
    path = Path(__file__).resolve().parents[2] / "atlas" / "graphs.json"
    sizes = Counter()
    routes = Counter()
    for graph in json.loads(path.read_bytes())["graphs"]:
        if graph["D"] != 2:
            continue
        m = graph["nv"]
        assert len(graph["edges"]) == 2 * m - 3
        for r in range(10):
            points = [polarized(i, r) for i in range(m)]
            if det(contact_matrix(points, graph["edges"])):
                break
        else:
            raise AssertionError(graph["id"])
        routes[r] += 1
        sizes[m] += 1
    print("Full odd rank by input count", sorted(sizes.items()), sum(sizes.values()))
    print("First nonsingular integer specialization", sorted(routes.items()))
    assert sum(sizes.values()) == 7918


def sparse(edges, m):
    for size in range(2, m):
        for subset in combinations(range(m), size):
            if sum(i in subset and j in subset for i, j in edges) > 2 * size - 3:
                return False
    return True


def tests():
    # Saturated indicator and integer minors without any atlas assumptions.
    for m in range(2, 7):
        cases = list(combinations(range(m), 2))
        found = bad = 0
        for edges in combinations(cases, 2 * m - 3):
            expected = sparse(edges, m)
            ok = False
            for r in range(3):
                points = [polarized(i, r) for i in range(m)]
                if det(contact_matrix(points, edges)):
                    ok = True
                    break
            assert ok == expected, (m, edges)
            found += int(ok)
            bad += int(not ok)
        print("Labelled", m, "rank full", found, "deficient", bad)
    for m in range(2, 16):
        points = [polarized(i, 0) for i in range(m)]
        edges = [(0, 1), *product((0, 1), range(2, m))]
        ref = joint_minor(points)
        expected = det(contact_matrix(points, edges))
        ratio = 1
        for i in range(2, m):
            ratio *= det([[*points[j], 1] for j in (0, 1, i)])
        assert ref and abs(expected) == abs(ref * ratio)
        if m >= 3:
            # Replace one edge of this basis by a duplicate.
            assert det(contact_matrix(points, edges[:-1] + edges[:1])) == 0
    print("One joint vs pair resolution and duplicate controls through 15 inputs")


if __name__ == "__main__":
    tests()
    test_atlas()
