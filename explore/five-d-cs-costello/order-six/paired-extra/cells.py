"""Count simplices of every determinant without enumerating them."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, lcm
import json
from periods import endpoints, LABELS, GRAPHS


def standard(edges):
    # Preserve edge order while numbering vertices by incidence bit mask.
    code = defaultdict(int)
    for i, (a, b) in enumerate(edges):
        code[a] |= 1 << i
        code[b] |= 1 << i
    idx = {v: i for i, v in enumerate(sorted(code, key=code.get))}
    return tuple(tuple(sorted((idx[a], idx[b]))) for a, b in edges)


def block(edges):
    # A singleton loop or link is a point. Otherwise require no loops
    # and connectivity after each vertex removal.
    if len(edges) == 1:
        return True
    adj = defaultdict(int)
    for a, b in edges:
        if a == b:
            return False
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    mask = sum(1 << a for a in adj)
    for v in adj:
        target = mask ^ (1 << v)
        seen = 0
        todo = target & -target
        while todo:
            i = todo & -todo
            seen |= i
            todo = (todo | adj[i.bit_length() - 1]) & target & ~seen
        if seen != target:
            return False
    return True


def greedy(edges):
    cells = {}
    tree = 0
    for i, (a, b) in enumerate(edges):
        a0 = cells.get(a, a)
        b0 = cells.get(b, b)
        if a0 != b0:
            tree |= 1 << i
            cells = {v: (b0 if x == a0 else x) for v, x in cells.items()}
            cells[a] = b0
            cells[b] = b0
    assert len(set(cells.values())) == 1
    return tree


def facets(edges):
    m = len(edges)
    tree = greedy(edges)
    n = tree.bit_count() + 1
    assert max(max(e) for e in edges) == n - 1
    for i in range(m):
        if (tree >> i) & 1:
            L = edges[:i] + edges[i + 1 :]
            if block(L) and (m == 2 or n == len(set(x for e in L for x in e))):
                yield L, ((0, 0),), 1
    masks = [(1 << i) | (1 << j) for i, j in edges]
    for U in range(1, (1 << n) - 1):
        if not U & (U - 1):
            continue
        S = sum(1 << i for i, e in enumerate(masks) if not e & ~U)
        h = U.bit_count() - 1 - (S & tree).bit_count()
        if not h or S.bit_count() < U.bit_count() - 1:
            continue
        L = tuple(e for i, e in enumerate(edges) if S >> i & 1)
        if not block(L) or len(set(x for e in L for x in e)) != U.bit_count():
            continue
        R = tuple(
            tuple(n if U >> v & 1 else v for v in e)
            for i, e in enumerate(edges)
            if not S >> i & 1
        )
        if block(R):
            yield L, R, h


@cache
def distribution(edges):
    if len(edges) == 1:
        return {1: 1}
    assert block(edges)
    result = Counter()
    for L, R, h in facets(edges):
        factor = comb(len(edges) - 2, len(L) - 1)
        b = distribution(standard(R))
        for d, p in distribution(standard(L)).items():
            for e, q in b.items():
                result[d * e * h] += p * q * factor
    assert result
    return dict(sorted(result.items()))


def data():
    groups = {GRAPHS[i]["core"]: endpoints(i) for i, _, _ in LABELS}
    checks = {}
    for i, edges in enumerate(
        (
            tuple(combinations(range(4), 2)),
            ((0, 1), (0, 2), (1, 2), (0, 3), (1, 3)),
            ((0, 1),) * 6,
            tuple((i, (i + 1) % 8) for i in range(8)),
        )
    ):
        d = distribution(standard(edges))
        checks[i] = d
        assert sum(d[t] * t for t in d) == [42, 5, 1, 1][i]
    out = {}
    sums = Counter()
    for i, t in sorted(groups.items()):
        d = distribution(standard(t))
        v = sum(k * n for k, n in d.items())
        out[i] = dict(cells=sum(d.values()), volume=v, indices=d)
        sums.update(d)
    return dict(
        tests=checks,
        cores=out,
        totals=dict(sorted(sums.items())),
        cells=sum(sums.values()),
        volume=sum(k * n for k, n in sums.items()),
        denominator=2 * lcm(*sums),
        subproblems=distribution.cache_info().currsize,
    )


if __name__ == "__main__":
    print(json.dumps(data(), indent=2))
