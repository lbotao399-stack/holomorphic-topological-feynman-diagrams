from collections import Counter
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import gcd

Q = [
    (k, i, j)
    for k in range(5)
    for i, j in combinations_with_replacement(range(5), 2)
    if (i != k or j != k)
]


def expand(q):
    a, b, c = q
    yield q, 2
    if a == b:
        yield (c, c, c), -1
    if a == c:
        yield (b, b, b), -1


def evalq(q, x):
    u = [0] * 5
    for (a, b, c), f in expand(q):
        u[a] += f * x[b] * x[c]
    return u


def vector(x, y):
    """The cubic bracket and 15 exterior products of evaluations."""
    V = Counter()
    for (a, b, c), f in expand(x):
        for (i, j, k), g in expand(y):
            if a == j:
                V[(0, i, *sorted((k, b, c)))] += f * g
            if a == k:
                V[(0, i, *sorted((j, b, c)))] += f * g
            if i == b:
                V[(0, a, *sorted((c, j, k)))] -= f * g
            if i == c:
                V[(0, a, *sorted((b, j, k)))] -= f * g
    for i, j in combinations(range(6), 2):
        v = [(z == i) - (z == j) for z in range(5)]
        A, B = evalq(x, v), evalq(y, v)
        for l, m in combinations(range(5), 2):
            w = A[l] * B[m] - A[m] * B[l]
            if w:
                V[(1, i, j, l, m)] += w
    return {k: z for k, z in V.items() if z}


def normal(v):
    v = {k: z for k, z in v.items() if z}
    g = reduce(gcd, v.values(), 0)
    if g > 1:
        v = {k: z // g for k, z in v.items()}
    return v


def solve():
    cols = []
    for i, j in combinations(range(70), 2):
        v = vector(Q[i], Q[j])
        cols.append((len(v), i, j, v))
    keep = {}
    ans = []
    for _, i, j, v in sorted(cols):
        v = dict(v)
        v[(2, i, j)] = 1
        while True:
            # Lexicographic elimination preserves a record in the keys (2,i,j).
            k = min(v)
            if k[0] == 2:
                ans.append([(i, j, a) for (_, i, j), a in v.items()])
                break
            if k not in keep:
                keep[k] = v
                break
            r = keep[k]
            q, a = r[k], v[k]
            v = normal({t: q * v.get(t, 0) - a * r.get(t, 0) for t in set(r) | set(v)})

    # Verify the bracket and each double-insertion condition over the integers.
    assert len(ans) == 2105
    basis = {(i, j): v for _, i, j, v in cols}
    for x in sorted(ans, key=len):
        total = Counter()
        for i, j, c in x:
            for k, w in basis[i, j].items():
                if k[0] != 2:
                    total[k] += c * w
        assert not any(total.values())
        print(len(x), *(z for t in x for z in t))


if __name__ == "__main__":
    solve()
