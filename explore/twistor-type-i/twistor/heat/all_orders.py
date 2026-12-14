"""Exact connected inventory checks, including arbitrary one-edge self-pairs."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json


@lru_cache(None)
def pairings(n):
    """Multisets of edges of one species. Repetitions of the same multiset counted once."""
    pairs = list(combinations_with_replacement(range(len(n)), 2))
    counts = list(n)
    result = []

    def walk(first, edges):
        result.append(tuple(edges))
        for m in range(first, len(pairs)):
            i, j = pairs[m]
            if counts[i] and counts[j] and (i != j or counts[i] >= 2):
                counts[i] -= 1
                counts[j] -= 1
                walk(m, edges + [(i, j)])
                counts[i] += 1
                counts[j] += 1

    walk(0, [])
    return result


def components(sites, edges):
    groups = [set([v]) for v in sites]
    for i, j in edges:
        touched = [g for g in groups if i in g or j in g]
        groups = [g for g in groups if g not in touched] + [set.union(*touched)]
    return len(groups)


@lru_cache(None)
def shapes(A, B):
    v = len(A)
    op = [i for i, a in enumerate(A) if a]
    result = Counter()
    for O, C in product(pairings(A), pairings(B)):
        e = len(O) + len(C)
        if e < v - 1 or e == 0 or components(range(v), O + C) != 1:
            continue
        c = components(op, O)
        i = len(O) - len(op) + c
        j = len(C) - (v - len(op) + c) + 1
        assert min(i, j) >= 0
        assert i + j == e - v + 1
        # One choice of a mark per edge in each edge multiset.
        result[len(O), len(C), c, i, j, any(x == y for x, y in O + C)] += e
    return result


def check():
    base = [(-2, 0, 3), (-1, 0, 3), (-1, 3, 0), (-1, 2, 1)]
    vertices = base + [
        (r, a, b)
        for r in range(3)
        for a, b in [(0, 1), (0, 2), (0, 3), (2, 0), (2, 1), (3, 0)]
    ]
    count = Counter()
    marked = Counter()
    for v in range(1, 5):
        for data in combinations_with_replacement(vertices, v):
            R, A, B = zip(*data)
            fixed = sum(3 - a - b for a, b in zip(A, B))
            jets = sum(3 * r + a + 2 * b for r, a, b in data)
            cost = sum(r + (1 if a else 2) for r, a, b in data)
            for (o, z, c, i, j, tad), n in shapes(A, B).items():
                r = sum(R) + o + 2 * z
                a, b = sum(A) - 2 * o, sum(B) - 2 * z
                d = a + b
                assert r == c + i + 2 * j - 2 + cost
                assert r >= max(R) and r >= -2
                assert v == d + 2 * (i + j) - 2 + fixed
                assert sum(R) + sum(B) + o == r + b
                assert jets + o + 2 * z - 1 == 3 * r + d + b - 1
                k = 2 * (i + j) + 2 - v
                assert k + fixed == 4 - d
                assert 3 * v - (2 * (o + z) + 1) - fixed == d - 1
                count["all"] += n
                count["tadpole"] += n * int(tad)
                count["no_active"] += n * (d == 0)
                if r >= 0 and max(R) == r:
                    assert R.count(r) == 1
                    assert i + j == 0 and d == A[R.index(r)] + B[R.index(r)] + v - 1
                    count["leading_transport"] += n
                if d and 0 <= k <= 3 and r >= 2:
                    assert d <= 4
                    if d == 4:
                        assert k == fixed == 0
                    assert 3 * r + d + b - 1 + (4 - d) == 3 * (r + 1) + b
                    assert 2 * r + a + 2 * b - (r + 1 + b) == r + d - 1
                    marked[k, d] += n
    assert set(marked) == {(k, d) for d in range(1, 5) for k in range(5 - d)}
    return dict(
        types=len(vertices),
        counts=count,
        possible=[[k, d, t] for (k, d), t in sorted(marked.items())],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
