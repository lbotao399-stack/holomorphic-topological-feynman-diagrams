"""Stand-alone checks of the hook argument and the all-flavour determinant."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
import hashlib
import json
from math import comb, prod


def det(raw):
    """Integer Bareiss algorithm with row pivoting."""
    a = [list(row) for row in raw]
    prior = sign = 1
    for j in range(len(a) - 1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            sign *= -1
        for i in range(j + 1, len(a)):
            for l in range(j + 1, len(a)):
                v = a[j][j] * a[i][l] - a[i][j] * a[j][l]
                assert v % prior == 0
                a[i][l] = v // prior
        prior = a[j][j]
    return sign * a[-1][-1]


@cache
def schur(x, p):
    q = len(x)
    assert len(p) <= q
    m = p + (0,) * (q - len(p))
    val = det([[t ** (m[j] + q - 1 - j) for j in range(q)] for t in x])
    denom = prod(a - b for i, a in enumerate(x) for b in x[i + 1 :])
    assert val % denom == 0
    return val // denom


def arm_pairs(m, s):
    """Free labels in strand s, with common width/height allowance m."""
    if s == 0:
        yield (), (), 0
        return
    labels = list(combinations_with_replacement(range(m - s + 1), s))
    for a, b in product(labels, repeat=2):
        yield a[::-1], b[::-1], s * s + sum(a) + sum(b)


def shape(N, a, b):
    s = len(a)
    if not s:
        return ()
    return (
        tuple(s + x for x in a)
        + (s,) * N
        + tuple(sum(y >= j for y in b) for j in range(1, b[0] + 1))
    )


def contains(big, small):
    return len(big) >= len(small) and all(i >= j for i, j in zip(big, small))


@cache
def gaussian(n, k):
    if k == 0:
        return {0: 1}
    if k < 0 or k > n:
        return {}
    c = Counter(gaussian(n - 1, k))
    c.update({j + n - k: w for j, w in gaussian(n - 1, k - 1).items()})
    return dict(c)


def check_pairs(m, nodes):
    # Nodes come from complementary Schur factors of one external
    # rectangle. Use actual containment and adjacent degrees for edges.
    edges = Counter()
    for s, h, p in nodes:
        for t, i, b in nodes:
            if i + 1 == h and contains(p, b):
                assert t + 1 == s
                edges[(s, h, p)] += 1
                edges[(t, i, b)] += 1
    assert len(edges) == len(nodes) == 2 ** m and set(edges.values()) == {1}
    spectra = []
    for k in range(1, m + 1):
        live = Counter((s, h, p) for s, h, p in nodes if s <= k)
        for s, h, p in nodes:
            for t, i, b in nodes:
                if i + 1 == h and s <= k and contains(p, b):
                    del live[s, h, p]
                    del live[t, i, b]
        assert all(s == k for s, h, p in live)
        computed = Counter(h for s, h, p in live)
        wanted = Counter()
        for u in range(k + 1, m + 1):
            for j, v in gaussian(u - 2, k - 1).items():
                wanted[k * k + 2 * u - 2 + 2 * j] += v
        assert computed == wanted
        spectra.append(sorted(computed.items()))
    return spectra


def signed_value(x, y, m, t):
    # Cauchy-Binet with all denominators cleared, w=1-t.
    def numerator(a):
        mat = []
        for r in x:
            d = prod(1 - r * s for s in y)
            mat.append([(d // (1 - r * s)) * (1 - a * (r * s) ** m) for s in y])
        return det(mat)

    d = numerator(0) * (1 - t) ** (len(x) - m)
    a = numerator(t)
    assert d and a % d == 0
    return a // d


def check(q, N):
    x = tuple(range(2, 2 + q))
    y = tuple(3 * j + 5 for j in range(q))
    m = q - N
    signed = [0] * (m + 1)
    nodes = []
    pairs = 0
    for s in range(m + 1):
        for a, b, h in arm_pairs(m, s):
            p, r = shape(N, a, b), shape(N, b, a)
            assert sum(p) == sum(r) == h + N * s
            pairs += 1
            signed[s] += (-1) ** h * schur(x, p) * schur(y, r)
            if p == r:
                nodes.append((s, h, p))
    assert pairs == comb(2 * m, m)
    # m+1 exact evaluations certify a polynomial of degree at most m.
    for t in range(-m, 1):
        assert signed_value(x, y, m, t) == sum(v * t**s for s, v in enumerate(signed))
    return pairs, signed, check_pairs(m, nodes)


def run():
    all_rows = []
    counts = Counter()
    longest = None
    for q in range(1, 9):
        for N in range(q):
            m = q - N
            pairs, signed, spectra = check(q, N)
            counts.update(
                dict(
                    ranks=1,
                    free_pairs=pairs,
                    rectangle_arrows=2 ** (m - 1),
                    cutoffs=m,
                    evaluations=m + 1,
                )
            )
            all_rows.append((q, N, signed, spectra))
            if m == 8:
                longest = spectra
        schur.cache_clear()
    return {
        **counts,
        "q8_N0_multiplicities_by_cutoff": longest,
        "sha256": hashlib.sha256(
            json.dumps(all_rows, separators=(",", ":")).encode()
        ).hexdigest(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
