"""GL5/Koszul alternating sums for determinant squared, before any transposition."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

if not __debug__:
    raise RuntimeError("Enable assertions")

zero = (0,) * 5


def total(words):
    words = list(words)
    return tuple(map(sum, zip(*words))) if words else zero


def multiply(*polys):
    result = Counter()
    for terms in product(*(p.items() for p in polys)):
        weight = total(t[0] for t in terms)
        m = 1
        for _, n in terms:
            m *= n
        result[weight] += m
    return result


@lru_cache(None)
def wedge(j):
    return Counter(
        tuple(int(i in s) for i in range(5)) for s in combinations(range(5), j)
    )


@lru_cache(None)
def symmetric(j):
    return Counter(
        tuple(s.count(i) for i in range(5))
        for s in combinations_with_replacement(range(5), j)
    )


@lru_cache(None)
def jet(r, d):
    # Koszul resolution of degree d above the generating degree r
    ans = Counter()
    for j in range(r, min(r + d, 5) + 1):
        for w, m in multiply(wedge(j), symmetric(r + d - j)).items():
            ans[w] += (-1) ** (j - r) * m
    assert min(ans.values()) >= 0
    return +ans


@lru_cache(None)
def slotpower(r, d, n):
    terms = jet(r, d).elements()
    choose = combinations_with_replacement if r == 2 else combinations
    return Counter(total(words) for words in choose(terms, n))


def det2(poly):
    rho = (4, 3, 2, 1, 0)
    v = 0
    for perm in permutations(rho):
        s = (-1) ** (sum(perm[i] < perm[j] for i, j in combinations(range(5), 2)))
        v += s * poly[tuple(r + 2 - p for r, p in zip(rho, perm))]
    return v


for a, b in [(2, 1), (4, 0), (1, 2)]:
    dmax = 10 - 2 * a - 4 * b
    counts = [0] * (dmax + 1)
    for l in range(dmax + 1):
        for x in combinations_with_replacement(range(dmax + 1), a):
            for y in combinations_with_replacement(range(dmax + 1), b):
                if sum(x) + sum(y) + l != dmax:
                    continue
                factors = [wedge(l)]
                for r, tup in [(2, x), (4, y)]:
                    for d, n in Counter(tup).items():
                        factors.append(slotpower(r, d, n))
                mult = det2(multiply(*factors))
                assert mult >= 0
                counts[l] += mult
    e = sum((-1) ** l * n for l, n in enumerate(counts))
    print(
        (a, b),
        "Koszul determinant-square counts",
        counts,
        "quotient",
        e,
        "exchange projection",
        e * int(a % 2 == 0),
    )
    assert e * int(a % 2 == 0) == 0
