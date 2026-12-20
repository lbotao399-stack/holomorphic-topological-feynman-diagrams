"""All D=2 atlas graphs with all insertions, and the symbolic count certificates."""

import json
from collections import Counter
from pathlib import Path

from sympy import expand, symbols


def check_linear_counts():
    # The identities are in a polynomial ring, before any finite specialization.
    n, s, w, t, i, r, u, v, d, m, h, k = symbols("n s w t i r u v d m h k")
    assert expand((s + 1 - 2 * (t - 1)) - (2 * (s - t + 1) - (s - 1))) == 0
    assert expand(2 * n + 1 - ((n + 2) - 1) - n) == 0
    assert expand(3 * (n + 1) - 2 * (2 * n + 1 - s) - s - (2 - (n + 1 - s))) == 0
    assert expand(n + 1 - w - (2 * n + 1 - s) - (s - n - w)) == 0
    for exp in (n + 1 - w - (2 * n + 1), n - w - 2 * n):
        assert expand(exp - (-n - w)) == 0
    assert expand(2 * (t + 2) - 3 - 1 - 2 * t) == 0
    assert expand(2 * (t - 1) + (t + 1) - (3 * t - 1)) == 0
    assert expand(3 * (t - 1) - u + v - (3 * t - 1) - (v - 2 - u)) == 0
    assert expand((v - 2) + (d - v) - (d - 2)) == 0
    assert expand((i - (t - 1)) + (t - w - i) + w - 1) == 0
    # Transfer of letters Y, flavour slots theta_I and extra derivatives.
    assert expand(3 * (n + 1) - 2 * (2 * n + 1) - (1 - n)) == 0
    assert expand(h * (1 - r) - (m + 1) + (h - 1) * (r - 1) - (-r - m)) == 0
    assert expand(-h * r - (m + 1) + (h - 1) * r - (-(r + m + 1))) == 0
    assert expand(h - k - (h - 1) - (1 - k)) == 0
    theta, letters, jets = -3 * n, 1 - n, 2 * n
    assert expand(theta + letters + 2 * jets) == 1
    assert expand(-2 * n - theta + letters) == 1
    assert expand(theta - letters + jets) == -1
    assert expand(2 * theta + 3 * jets) == 0
    print(
        "Symbolic counts, antifield deficits, transfer weights and physical charges passed"
    )


def components(adj, vertices):
    left = set(vertices)
    while left:
        todo = [left.pop()]
        component = set(todo)
        while todo:
            children = adj[todo.pop()] & left
            left -= children
            component.update(children)
            todo.extend(children)
        yield component


def all_graphs():
    path = Path(__file__).resolve().parents[2] / "atlas" / "graphs.json"
    summary = Counter()
    for graph in json.loads(path.read_bytes())["graphs"]:
        if graph["D"] != 2:
            continue
        n = graph["n"]
        vertices = set(range(graph["nv"]))
        edges = graph["edges"]
        assert len(vertices) == n + 2 and len(edges) == 2 * n + 1
        adj = [set() for _ in vertices]
        for left, right in edges:
            assert left != right and right not in adj[left]
            adj[left].add(right)
            adj[right].add(left)
        deg = list(map(len, adj))
        assert min(deg) >= 2
        # Count every proper induced edge set by its last vertex.
        bits = [sum(1 << j for j in neighbors) for neighbors in adj]
        nums = [0] * (1 << len(vertices))
        for mask in range(1, len(nums)):
            front = mask.bit_length() - 1
            smaller = mask ^ (1 << front)
            nums[mask] = nums[smaller] + (bits[front] & smaller).bit_count()
            assert not nums[mask] or nums[mask] <= 2 * mask.bit_count() - 3
        summary["sets"] += len(nums) - 1
        summary["graphs"] += 1

        # All root placements. Independently impose output, valence and
        # total antifield necessities before testing fan/spider topology.
        for root in vertices:
            summary["root"] += 1
            rest = vertices - {root}
            for W in [None, *rest]:
                if any(deg[j] > 3 for j in rest if j != W):
                    continue
                if W is None:
                    if sum(3 - deg[j] for j in rest) < 2:
                        continue
                elif len(edges) - deg[root] > n:
                    continue
                assert adj[root] == rest and len(list(components(adj, rest))) == 1
                assert sum(len(adj[j] & rest) for j in rest) == 2 * n
                if W is None:
                    assert sorted(deg[j] for j in rest) == [2, 2] + [3] * (n - 1)
                    summary["fan"] += 1
                else:
                    arms = list(components(adj, rest - {W}))
                    assert sum(map(len, arms)) == n and len(arms) == deg[W] - 1
                    for arm in arms:
                        assert len(arm & adj[W]) == 1
                        assert sorted(deg[j] for j in arm) == [2] + [3] * (len(arm) - 1)
                    summary["spider"] += 1

        # Both orientations matter when the left operator has no antifields.
        for first, second in edges:
            parts = list(components(adj, vertices - {first, second}))
            summary["mark"] += 1
            can_survive = True
            for T in parts:
                t = len(T)
                internal = sum(len(adj[j] & T) for j in T) // 2
                spokes = sum(deg[j] for j in T) - 2 * internal
                assert internal + spokes == 2 * t
                if internal > t or sum(deg[j] > 3 for j in T) > 1:
                    can_survive = False
                    break
                if internal == t:
                    assert max(deg[j] for j in T) > 3 or all(deg[j] == 3 for j in T)
                    can_survive = False
                    break
                assert internal == t - 1 and spokes == t + 1
                assert T & adj[first] and T & adj[second]
                assert sum(deg[j] for j in T) == 3 * t - 1
                for W in T:
                    if any(deg[j] > 3 for j in T - {W}):
                        continue
                    assert sum(deg[j] == 2 for j in T - {W}) == deg[W] - 2
                    summary["W placement"] += 1
            if not can_survive:
                continue
            summary["forest"] += 1
            for A, B in ((first, second), (second, first)):
                if any(deg[j] > 3 for j in vertices - {A, B}):
                    continue
                if any(len(adj[A] & T) > 1 for T in parts):
                    continue
                assert len(adj[A]) == len(parts) + 1 and len(adj[B]) == n + 1
                for T in parts:
                    assert T <= adj[B] and len(T & adj[A]) == 1
                    assert sum(deg[j] == 2 for j in T) == 1
                    assert max(len(T & adj[j]) for j in T) <= 2
                    assert len(T & adj[next(iter(T & adj[A]))]) <= 1
                summary["paths"] += 1
                if len(parts) == n:
                    assert len(adj[A]) == n + 1
                    summary["singletons"] += 1
    assert summary["graphs"] == 7918
    print("All H=2, T=0 atlas graphs through seven loops")
    for case, count in summary.items():
        print(case, count)


if __name__ == "__main__":
    check_linear_counts()
    all_graphs()
