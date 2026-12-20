"""Exact pairing ranks on the special fibre. No symbolic packages required."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from math import comb, factorial


def monomials(n, d, K, start=0, strict=False):
    if n == 0:
        if d == 0:
            yield ()
        return
    for token in range(start, K * (d // n + 1)):
        deg, colour = divmod(token, K)
        for tail in monomials(n - 1, d - deg, K, token + strict, strict):
            yield ((deg, colour),) + tail


def signed_orderings(a):
    for p in permutations(range(len(a))):
        sign = (-1) ** sum(i > k for pos, i in enumerate(p) for k in p[pos + 1 :])
        yield sign, tuple(a[i] for i in p)


def combine(a, b):
    return tuple(x + y for x, y in zip(a, b))


def add_spin(p, q):
    return tuple(combine(x, y) for x, y in zip(p, q))


def determinant(word, K):
    out = Counter()
    for sign, row in signed_orderings(word):
        spins = tuple(tuple(int(c == i) for i in range(K)) for _, c in row)
        out[tuple(d for d, _ in row), spins] += sign
    return out


def product(f, g):
    result = Counter()
    for (u, s), c in f.items():
        for (v, t), d in g.items():
            result[combine(u, v), add_spin(s, t)] += c * d
    return Counter({key: val for key, val in result.items() if val})


def permanent(word, j, m, K):
    # Distinct permutations, grouped into ordered sites with j entries each.
    out = Counter()
    for row in set(permutations(word)):
        sites = [row[i * j : (i + 1) * j] for i in range(m)]
        degrees = tuple(sum(x[0] for x in site) for site in sites)
        spins = tuple(
            tuple(sum(c == i for _, c in site) for i in range(K)) for site in sites
        )
        out[degrees, spins] += 1
    return out


def coefficient(f, g, target):
    # The selected monomial has coefficient +1 in prod_{i>k}(u_i-u_k)^j.
    result = 0
    for (u, s), c in f.items():
        v = tuple(x - y for x, y in zip(target, u))
        d = g.get((v, s))
        if d:
            for site in s:
                for power in site:
                    c *= factorial(power)
            result += c * d
    return result


def rank(rows):
    pivots = {}
    for row in rows:
        row = [Fraction(x) for x in row]
        for i in range(len(row)):
            value = row[i]
            if not value:
                continue
            if i not in pivots:
                pivots[i] = [x / value for x in row]
                break
            row = [x - value * y for x, y in zip(row, pivots[i])]
    return len(pivots)


def check(m, j, K):
    top = j * comb(m, 2)
    target = tuple(i * j for i in range(m))
    dets = [
        (d, determinant(word, K))
        for d in range(top + 1)
        for word in monomials(m, d, K, strict=True)
    ]
    dual = defaultdict(list)
    for ids in combinations_with_replacement(range(len(dets)), j):
        d = sum(dets[i][0] for i in ids)
        if d <= top:
            value = dets[ids[0]][1]
            for i in ids[1:]:
                value = product(value, dets[i][1])
            dual[d].append(value)
    ranks = []
    for d in range(top + 1):
        values = dual[top - d]
        if not values:
            ranks.append(0)
            continue
        fs = (permanent(word, j, m, K) for word in monomials(j * m, d, K))
        ranks.append(rank([coefficient(f, g, target) for g in values] for f in fs))
    expected = comb(j + K - 1, j) ** m
    print(
        f"m={m}, j={j}, K={K}: F fibre ranks by degree {ranks}, total={sum(ranks)}, expected={expected}"
    )
    assert sum(ranks) == expected


if __name__ == "__main__":
    for test in [(2, 2, 3), (2, 3, 2), (3, 2, 2), (3, 2, 3)]:
        check(*test)
