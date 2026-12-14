"""Reverse signs after integrating all three parallel-spoke fractions."""

from math import lcm
import json
import core
import disk_map as dm
from moving_sign import cleared


def quadrature():
    points, n = core.nodes()
    assert len(points) == 123 and n == 190
    den = lcm(*(w.denominator for a, b, c, w in points))
    grid = []
    for a, b, c, w in points:
        u = [8 * v for v in (a, b, c)]
        assert all(v.denominator == 1 for v in u)
        grid.append((list(map(int, u)), int(den * w)))
    return den, grid


def evaluate(T, t, grid):
    E = dm.tri.diags(T)
    groups = [
        [j for j, (a, b) in enumerate(E) if a < 3 and b == v] for v in range(3, 9)
    ]
    assert max(map(len, groups)) == 2
    pairs = [g for g in groups if len(g) == 2]
    assert len(pairs) == 3 and len(t) == 18 and min(t) > 0
    z = 0
    for node, w in grid:
        tt = [8 * x for x in t]
        for (i, j), v in zip(pairs, node):
            tt[i], tt[j] = v * (t[i] + t[j]), (8 - v) * (t[i] + t[j])
        z += w * cleared(T, tt)
    return z


def main():
    den, grid = quadrature()
    q = dm.receipt("spoke_inputs")
    assert set(q) == set(dm.receipt("../planar/triangle/moving_sign_inputs")["corner"])
    disks = dm.tri.tri(6)
    rows = {}
    for j, t in q.items():
        T = disks[int(j)]
        a, b = evaluate(T, [1] * 18, grid), evaluate(T, t, grid)
        assert a * b < 0 and (a > 0) == (j == "1095")
        rows[j] = [a, b]
    return dict(denominator=den, rows=rows)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
