"""Check the area identity on the four- and six-loop censuses over the rationals."""

import json
import sys
from itertools import combinations, pairwise
from pathlib import Path

from flint import fmpq as Q
from flint import fmpq_mat

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[5]
census = root / "explore/five-d-cs-costello/order-six/census"


def sub(p, q):
    return p[0] - q[0], p[1] - q[1]


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def check(edges, t, tau, marks):
    """Intersect each segment or ray directly in the original potential plane."""
    n = len(marks) + min(marks)
    b = fmpq_mat(n - 1, len(edges))
    for j, (v, w) in enumerate(edges):
        if v < n - 1:
            b[v, j] = -1
        if w < n - 1:
            b[w, j] = 1
    currents = b.transpose()
    for j, value in enumerate(t):
        for k in range(n - 1):
            currents[j, k] /= value
    out = [[] for _ in range(n)]
    src = fmpq_mat(n - 1, 2)
    external = ((2 * tau, tau), (-Q(1), Q(0)), (Q(0), -Q(1)), (1 - 2 * tau, 1 - tau))
    for v, z in zip(marks, external, strict=True):
        out[v].append(z)
        if v < n - 1:
            src[v, 0], src[v, 1] = z
    potentials = (b * currents).solve(src)
    flows = currents * potentials
    p = list(map(tuple, potentials.tolist())) + [(Q(0), Q(0))]
    arcs = []
    for (v, w), resistance, z in zip(edges, t, flows.tolist(), strict=True):
        x, y = z
        assert sub(p[w], p[v]) == (x * resistance, y * resistance)
        out[v].append((x, y))
        out[w].append((-x, -y))
        arcs.append((v, w, z, resistance))
    for v, z in zip(marks, external, strict=True):
        arcs.append((v, None, z, None))
    total = 0
    for flags in out:
        u, v, w = flags
        assert all(sum(x) == 0 for x in zip(*flags))
        total += abs(det(u, v))
    counts = [0, 0, 0]
    for (i, j, u, r), (k, l, v, s) in combinations(arcs, 2):
        cross = det(u, v)
        assert cross
        if i == k or j == k or i == l or (j is not None and j == l):
            continue
        delta = sub(p[k], p[i])
        x = det(delta, v) / cross
        y = det(delta, u) / cross
        if x <= 0 or y <= 0 or (r and x >= r) or (s and y >= s):
            continue
        total += 2 * abs(cross)
        counts[(r is None) + (s is None)] += 1
    assert total == 1 + tau
    return counts


def run(h):
    graphs = json.loads((census / f"graphs_{h}.json").read_text())
    counts = [0, 0, 0]
    for i, row in enumerate(graphs):
        edges = [e for chain in row["chains"] for e in pairwise(chain)]
        t = [3 + (37 * j * j + 11 * j + 41 * i) % 1031 for j in range(len(edges))]
        marks = list(range(h, h + 4))
        tau = Q(1, 5) if i % 2 else Q(2, 7)
        data = check(edges, t, tau, marks)
        counts = [a + b for a, b in zip(counts, data, strict=True)]
    print(
        "loops", (h + 2) // 2, "graphs", len(graphs), "crossings", *counts, flush=True
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    for h in (6, 10):
        run(h)
