"""All-rank tests of the exceptional spectra in the four-point closure proof."""

import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from braid import Braids
from scatter import reflection


def spectrum(n, q):
    # Powers of a primitive 2q-th root squaring to r. Permute the two
    # equal-dimension theta sectors if necessary.
    if n == 2:
        return [-4, q - 2] + ([2] if q > 5 else [])
    return [-2 * n, -n, q - n, q, 2] + ([-2] if n > 3 else [])


def classify(n, q, events):
    e = [v % (2 * q) for v in spectrum(n, q)]
    m = len(e)
    assert len(set(e)) == m
    events["spectra", m] += 1
    # A cyclic permutation of L blocks through the vacuum requires the full orbit.
    for L in range(2, m + 1):
        if 2 * q % L:
            continue
        group = [(e[0] + j * (2 * q // L)) % (2 * q) for j in range(L)]
        if all(y in e for y in group):
            slots = tuple(e.index(x) for x in group)
            assert q == 2 * n + 2 and slots == (0, 4)
            events["vacuum orbit", m] += 1

    for z in e:
        if all((z + e[0] - b) % (2 * q) in e for b in e):
            slots = tuple(e.index((z + e[0] - b) % (2 * q)) for b in e)
            assert (n, q, slots) in [(2, 5, (1, 0)), (3, 10, (3, 2, 1, 0, 4))]
            events["dual permutation", m] += 1
    if m != 6:
        return
    differences = defaultdict(list)
    for i, a in enumerate(e):
        for j, b in enumerate(e):
            if i != j:
                differences[(a - b) % (2 * q)].append((i, j))
    for pairs in differences.values():
        for triple in combinations(pairs, 3):
            if len(set(sum(triple, ()))) == 6:
                assert n == 4
                assert tuple(sorted(triple)) in [
                    ((0, 1), (2, 3), (5, 4)),
                    ((1, 0), (3, 2), (4, 5)),
                ]
                events["three equal ratios", m] += 1
    for tri in combinations(range(m), 3):
        products = sorted((e[i] + e[j]) % (2 * q) for i, j in combinations(tri, 2))
        remaining = sorted((2 * v) % (2 * q) for j, v in enumerate(e) if j not in tri)
        assert products != remaining
        events["symmetric-square exclusions", m] += 1


def exception():
    # If a bilinear similitude existed, F would be an isometry and its
    # diagonal entries on the two paired slots would coincide.
    a = Braids(3, 7)
    D, _, F, _ = reflection(a)
    z = a.mul(D[0], D[3])
    assert all(a.mul(D[i], D[j]) == z for i, j in enumerate((3, 2, 1, 0, 4)))
    diff = F[0][0] - F[3][3]
    assert diff == a.root(6) - a.root(4) - 2 and diff
    print("ranks 3 7 paired diagonal difference", diff)


def signature(n, m):
    q = n + m

    def sign(j):
        assert n * j % q
        return (-1) ** (n * j // q)

    d = sign(n - 1) * sign(n + 1)
    W = [1, d]
    if min(n, m) > 2:
        W.extend([d, d * sign(n - 2) * sign(n + 2)])
    if m >= 4:
        W.append(sign(n - 1) * sign(n + 3))
    if n >= 4:
        W.append(sign(n + 1) * sign(n - 3))
    return W.count(1), W.count(-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    totals = Counter()
    signatures = Counter()
    for q in range(5, 97):
        for n in range(2, (q + 1) // 2):
            if gcd(n, q) != 1:
                continue
            classify(n, q, totals)
            p, b = signature(n, q - n)
            assert p + b == len(spectrum(n, q))
            assert (p, b) == signature(q - n, n)
            signatures[p, b] += 1
    for (tag, m), v in sorted(totals.items()):
        print(tag, "dimension", m, v)
    print("signatures", sorted(signatures.items()))
    exception()
    for n, m in [
        (2, 3),
        (2, 5),
        (2, 7),
        (3, 4),
        (3, 5),
        (3, 7),
        (4, 5),
        (4, 7),
        (5, 6),
    ]:
        print("ranks", n, m, "signature", signature(n, m))
