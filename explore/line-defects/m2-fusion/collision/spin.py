"""Exact integer ranks for signed polynomial restriction and collision conditions."""

from collections import Counter
from functools import reduce
from itertools import permutations, product
from math import gcd


def compositions(total, length):
    if length == 1:
        yield (total,)
    else:
        for x in range(total + 1):
            for others in compositions(total - x, length - 1):
                yield (x, *others)


def sw(t, i, k):
    if i == k:
        return t
    return t[:i] + (t[k],) + t[i + 1 : k] + (t[i],) + t[k + 1 :]


def basis(j, m, n, sigma, words, d):
    # F(g q)=sign(g)^twist P_g F(q) for the block normalizer.
    moves = []
    for a in range(m):
        for k in range(j - 1):
            i = a * j + k
            moves.append((0, 0, ((i, i + 1),), sigma))
        if a + 1 < m:
            pairs = tuple((a * j + t, a * j + t + j) for t in range(j))
            moves.append((a, a + 1, pairs, sigma**j))
    for k in range(n - 1):
        i = m * j + k
        moves.append((m + k, m + k + 1, ((i, i + 1),), sigma))
    seen = set()
    for seed in product(compositions(d, m + n), words):
        if seed in seen:
            continue
        seen.add(seed)
        out = {seed: 1}
        todo = [seed]
        zero = False
        while todo:
            e, w = todo.pop()
            for l, r, pairs, s in moves:
                w1 = w
                for i, k in pairs:
                    w1 = sw(w1, i, k)
                v = sw(e, l, r), w1
                c = s * out[e, w]
                if v in out:
                    if out[v] != c:
                        zero = True
                else:
                    out[v] = c
                    seen.add(v)
                    todo.append(v)
        if not zero:
            yield out


def trim(row):
    return {k: v for k, v in row.items() if v}


def rank(rows):
    pivots = {}
    for row in rows:
        row = trim(row)
        while row:
            key = min(row)
            if key not in pivots:
                pivots[key] = row
                break
            pivot = pivots[key]
            a, b = pivot[key], row[key]
            g = gcd(a, b)
            row = trim(
                {
                    k: (a // g) * row.get(k, 0) - (b // g) * pivot.get(k, 0)
                    for k in row.keys() | pivot.keys()
                }
            )
            g = reduce(gcd, row.values(), 0)
            if g > 1:
                row = {k: v // g for k, v in row.items()}
    return len(pivots)


def restrict(p, j, m):
    f = Counter()
    for (e, w), c in p.items():
        ee = tuple(sum(e[i * j : i * j + j]) for i in range(m)) + e[m * j :]
        f[ee, w] += c
    return trim(f)


def all_conditions(p, j, m, n, sigma):
    pair = Counter()
    remark = Counter()
    if n:
        # Mixed pair. At equality the full colour is signed symmetric.
        # The top projection of the normal derivative vanishes.
        # Compute that projection by sorting the j+1 involved site colours.
        for (e, w), c in p.items():
            f = (e[0] + e[m], *e[1:m], *e[m + 1 :])
            pair["v", f, w] += c
            pair["v", f, sw(w, 0, m * j)] -= sigma * c
            wt = w[:j] + (w[m * j],)
            if sigma == -1 and len(set(wt)) < len(wt):
                continue
            inv = sum(u > v for i, u in enumerate(wt) for v in wt[i + 1 :])
            projected = tuple(sorted(wt)) + w[j : m * j] + w[m * j + 1 :]
            pair["d", f, projected] += (e[0] - j * e[m]) * sigma**inv * c
    if m >= 2:
        assert j == 2
        # For j=2 the exchange parity already removes the linear
        # component in channel l=2. At equality only l=0 survives.
        for (e, w), c in p.items():
            f = (e[0] + e[1], *e[2:])
            pair["c", f, w] += c
            pair["c", f, sw(w, 0, j)] -= sigma * c
    if n >= j:
        for (e, w), c in p.items():
            a, b = e[0], sum(e[m : m + j])
            rest = e[1:m] + e[m + j :]
            remark["r", a, b, rest, w] += c
            w1 = w
            for i in range(j):
                w1 = sw(w1, i, m * j + i)
            remark["r", b, a, rest, w1] -= sigma**j * c
    return trim(pair), trim(remark)


def check(j, m, n, sigma, counts, dmax):
    N = m * j + n
    assert N == sum(counts)
    words = sorted(
        set(permutations(tuple(i for i, v in enumerate(counts) for _ in range(v))))
    )
    actual = []
    extra = []
    for d in range(dmax + 1):
        images = []
        for p in basis(j, 0, N, sigma, words, d):
            image = restrict(p, j, m)
            assert all_conditions(image, j, m, n, sigma) == ({}, {}), (
                j,
                m,
                n,
                sigma,
                d,
                image,
            )
            images.append(image)
        observed = rank(images)
        tests = [
            all_conditions(f, j, m, n, sigma) for f in basis(j, m, n, sigma, words, d)
        ]
        pairs = len(tests) - rank(a for a, b in tests)
        predicted = len(tests) - rank(a | b for a, b in tests)
        assert predicted == observed, (j, m, n, sigma, d, predicted, observed)
        actual.append(observed)
        extra.append(pairs - predicted)
    print(
        f"j={j} blocks={m} singles={n} sign={sigma:+} weight={counts} image={actual}, pair excess={extra}"
    )


if __name__ == "__main__":
    for s in (1, -1):
        check(2, 1, 2, s, (2, 1, 1), 6)
        check(2, 2, 1, s, (2, 2, 1), 5)
        check(2, 2, 2, s, (2, 2, 2), 4)
        check(2, 3, 0, s, (2, 2, 2), 4)
        check(3, 1, 3, s, (2, 2, 2), 4)
    check(3, 1, 3, 1, (6,), 8)
    check(3, 1, 4, 1, (7,), 8)
