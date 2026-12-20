"""Exterior rank for axis polarizations, including dx and internal contractions."""

from collections import Counter
from itertools import combinations, product


def independent(rows, vertices):
    """Difference covectors are independent iff each coordinate graph is acyclic."""
    parent = list(range(3 * vertices))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for a, b, omitted in rows:
        for k in range(3):
            if k == omitted:
                continue
            x = root(3 * a + k)
            y = root(3 * b + k)
            if x == y:
                return False
            parent[x] = y
    return True


def check(m, n):
    # Use a superset of physical graphs. The incidence tests need no Laman filter.
    options = [(i, j) for i, j in combinations(range(m + n), 2) if j >= m]
    stats = Counter()
    for edges in combinations(options, 2 * n):
        degree = Counter(v for edge in edges for v in edge)
        if min(degree[i] for i in range(m)) == 0:
            continue
        if any(degree[j] not in (2, 3) for j in range(m, m + n)):
            continue
        internal = sum(i >= m for i, j in edges)
        original = 2 * n - internal
        for dx in range(1 << original):
            if any(
                sum((dx >> s) & 1 for s, (i, _) in enumerate(edges) if i == v) > 2
                for v in range(m)
            ):
                continue
            rows = []
            for s, (i, j) in enumerate(edges):
                omitted = -1 if i >= m or (dx >> s) & 1 else i % 3
                rows.append((i, j, omitted))
            ok = independent(rows, m + n)
            stats["tested"] += 1
            if n + internal > 2 * m - 3:
                stats["forbidden"] += 1
                assert not ok
            if ok:
                stats["survivors"] += 1
                assert n + internal <= 2 * m - 3
                if n == 2 * m - 3:
                    assert all(
                        sum((dx >> s) & 1 for s, (i, _) in enumerate(edges) if i == v)
                        <= 1
                        for v in range(m)
                    )
    return stats


def main():
    total = Counter()
    for m, n in product((2, 3), range(1, 5)):
        total.update(check(m, n))
    assert total["survivors"] and total["forbidden"]
    print(
        f"incidence and dx tests {total['tested']}, forbidden {total['forbidden']}, independent {total['survivors']}"
    )
    for m in range(2, 51):
        polar = [0, 1] + [2] * (m - 2)
        links = [(0, 1)] + [(i, j) for j in range(2, m) for i in (0, 1)]
        rows = [(v, m + h, polar[v]) for h, pair in enumerate(links) for v in pair]
        assert independent(rows, m + len(links))
        assert not independent(
            rows + [(0, m + len(links), 0), (1, m + len(links), 1)], m + len(links) + 1
        )
    print(
        "two-base graphs m=2..50 saturate and every tested extra repeated link vanishes"
    )
    # Two unrelated odd directions at one leaf evade the common-polarization argument.
    assert independent([(0, 2, 0), (1, 2, 1), (0, 3, 2), (1, 3, 1)], 4)
    assert not independent([(0, 2, 0), (1, 2, 1), (0, 3, 0), (1, 3, 1)], 4)
    print(
        "negative control on 2 leaves at 2 loops: changing dtheta within leaf 1 restores full rank"
    )


if __name__ == "__main__":
    main()
