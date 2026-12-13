"""Incidence check including repeated attachments on the curved line."""

from itertools import combinations, combinations_with_replacement, permutations, product
import json

from flint import fmpz_mat


def configurations(n, labels):
    # Bulk vertices are labelled, all endpoint orders are bounded together.
    bend = labels == "AB"
    pairs = list(combinations(labels, 2))
    for v in range(2 * n - 1):
        if v >= 2 and 3 * v - (2 * n - v) > 3 * v - 4:
            continue
        available = list(combinations(range(v), 2))
        for count in range(len(available) + 1):
            direct = n - 2 * v + count
            if direct < 0 or (count and 2 * count > 3 * v - 4):
                continue
            for internal in combinations(available, count):
                free = [3 - sum(i in edge for edge in internal) for i in range(v)]
                if min(free, default=0) < 0:
                    continue
                # Any bulk subgraph violating the dilation bound is zero.
                if any(
                    2 * sum(i in group and j in group for i, j in internal) > 3 * size - 4
                    for size in range(2, v + 1)
                    for group in combinations(range(v), size)
                ):
                    continue
                possible = []
                for number in free:
                    possible.append(
                        [
                            w
                            for w in combinations_with_replacement(labels, number)
                            if all(w.count(h) <= 1 or (bend and h == "B") for h in labels)
                        ]
                    )
                for legs in product(*possible):
                    # Quotient permutations preserving all line labels, before endpoint orders.
                    def move(p):
                        bulk = tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in internal))
                        marks = tuple(legs[i] for i in sorted(range(v), key=p.__getitem__))
                        return bulk, marks

                    if min(move(p) for p in permutations(range(v))) != (internal, legs):
                        continue
                    for dx in combinations_with_replacement(pairs, direct):
                        types = ["."] * v
                        edges = list(internal)
                        for j, w in enumerate(legs):
                            for a in w:
                                edges.append((j, len(types)))
                                types.append(a)
                        for a, b in dx:
                            edges.append((len(types), len(types) + 1))
                            types.extend([a, b])
                        assert len(edges) == n + v and len(types) == 2 * n
                        yield tuple(types), edges


def partition(types, edges):
    sets = [{i} for i in range(len(types))]
    for i, j in edges:
        union = sets[i] | sets[j]
        for k in union:
            sets[k] = union
    return [grp for i, grp in enumerate(sets) if i == min(grp)]


def measure(kind):
    m = len(kind)
    u = kind.count(".")
    targets = set(kind) - {"."}
    # Free directions of a translated cluster before its next merger.
    horizontal = 2 if not targets else int(len(targets) == 1)
    spectral = 2 if not targets else 0
    return 4 * u + (m - u) - horizontal - spectral


def direct_rank(types, edges):
    # Exact affine model for the merger count. The bend is straightened
    # here. The comparison on the actual curve uses sublevel intervals.
    directions = {
        ".": [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)],
        "A": [(1, 0, 0, 0)],
        "B": [(1, 1, 0, 0)],
        "C": [(1, -2, 0, 0)],
    }
    columns = [(i, w) for i, kind in enumerate(types) for w in directions[kind]]
    matrix = [
        [w[k] * (int(i == a) - int(i == b)) for i, w in columns] for a, b in edges for k in range(4)
    ]
    return fmpz_mat(matrix).rank() if matrix else 0


def audit(types, edges, bend):
    total = measure(types)
    n = len(edges)
    stats = {"subsets": 0, "strict_UV": 0, "curved_UV": 0, "mixed": 0, "IR": 0, "min_IR": 100}
    for mask in range(1 << n):
        chosen = [edge for j, edge in enumerate(edges) if mask >> j & 1]
        dim = 0
        mixed = False
        marginal = False
        for comp in partition(types, chosen):
            kinds = [types[i] for i in comp]
            dim += measure(kinds)
            if len(comp) == 1:
                continue
            labels = set(kinds) - {"."}
            v = kinds.count(".")
            m = len(kinds) - v
            e = sum(i in comp for i, _ in chosen)
            if len(labels) > 1:
                mixed = True
                continue
            if not labels:
                assert 2 * e <= 3 * v - 4
            elif not (bend and labels == {"B"}) and 2 * e > 3 * v + m - 2:
                return None
            b = e - v + int(not labels)
            assert b >= 0
            margin = measure(kinds) - 3 * e + b
            if margin == 0:
                assert bend and labels == {"B"} and 3 * v + m - 2 * e == 1
                marginal = True
            assert margin >= 0
        assert dim == direct_rank(types, chosen)
        stats["subsets"] += 1
        if mask:
            label = "mixed" if mixed else "curved_UV" if marginal else "strict_UV"
            stats[label] += 1
        if mask + 1 < (1 << n):
            margin = 3 * (n - len(chosen)) - total + dim
            assert margin > 0
            stats["IR"] += 1
            stats["min_IR"] = min(stats["min_IR"], margin)
    return stats


def summary(labels, n):
    stats = {}
    for types, edges in configurations(n, labels):
        components = partition(types, edges)
        names = [set(types[i] for i in block) - {"."} for block in components]
        if any(len(a) < 2 for a in names):
            continue
        row = audit(types, edges, labels == "AB")
        if not row:
            continue
        stats["graphs"] = stats.get("graphs", 0) + 1
        if any(len(a) == 3 for a in names):
            stats["touches_three"] = stats.get("touches_three", 0) + 1
        if row["curved_UV"]:
            stats["needs_curvature"] = stats.get("needs_curvature", 0) + 1
        for k, val in row.items():
            stats[k] = min(stats.get(k, 100), val) if k == "min_IR" else stats.get(k, 0) + val
    return stats


if __name__ == "__main__":
    print(
        json.dumps(
            {
                key: [summary(labels, n) for n in range(1, 5)]
                for key, labels in [("rounded", "AB"), ("three", "ABC")]
            },
            indent=2,
            sort_keys=True,
        )
    )
