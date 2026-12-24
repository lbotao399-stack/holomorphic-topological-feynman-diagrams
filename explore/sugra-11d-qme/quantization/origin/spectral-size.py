"""Uniform size bounds for the planar and normal factors."""

import sys
from collections import defaultdict
from functools import cache
from itertools import combinations, count
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from resonances import check, dimensions


def normal(d, n):
    # None excludes all normal slots. Zero means only diagonal ones.
    if n is None:
        return 0
    if n == 0:
        return int(d % 2 == 0)
    if n % 2 == 0:
        return 0 if d % 2 else 1 + 2 * ((d + 2) // n)
    top = (d + 2) // n
    return top + int(top % 2 == d % 2)


@cache
def cost(m, n=None):
    total = 0
    for d in count(1):
        if m <= 0:
            return total
        take = min(m, d + 3 + normal(d, n))
        total += take * d
        m -= take


def index_bound(k, ns):
    for r in count(1):
        if r > k - 2 or min(cost(2 * r - 18, n) for n in ns) > 4 * k - 3:
            return r - 1


def spectral_bound(k):
    for n in count(3):
        if n * 2 > k or cost(n * 4 - 25) > 4 * (k - n) + 1:
            return n - 1


def near_minimum(m):
    """All exterior monomials strictly below the new bound."""
    cutoff = cost(m + 1) - 2
    max_weight = cutoff - cost(m - 1)
    letters = [(w, i) for w in range(1, max_weight + 1) for i in range(w + 3)]
    prefix = [0]
    for w, _ in letters:
        prefix.append(prefix[-1] + w)

    def visit(first, left, budget, word):
        if not left:
            yield word
            return
        for j in range(first, len(letters) - left + 1):
            if prefix[j + left] - prefix[j] > budget:
                return
            yield from visit(
                j + 1, left - 1, budget - letters[j][0], word + (letters[j],)
            )

    return visit(0, m, cutoff, ())


def planar_check(m):
    # A row at weight B+1 cannot come from a word of maximum weight
    # at most B unless one of its fusions creates this letter.
    owners = defaultdict(int)
    pivots = []
    for word in near_minimum(m):
        b, i = word[-1]
        chosen = None
        for u, v in combinations(range(m), 2):
            x, a = word[u]
            y, c = word[v]
            if x + y != b + 1 or not a * (y + 2) - c * (x + 2):
                continue
            row = word[:u] + word[u + 1 : v] + word[v + 1 :] + ((b + 1, a + c - 1),)
            owners[row] += 1
            if v == m - 1 and x == 1:
                assert a * (b + 2) - 3 * i
                chosen = row
        assert chosen is not None
        pivots.append(chosen)
    assert all(owners[row] == 1 for row in pivots)
    return len(pivots)


def small_orders():
    frames = {sum(c) for j in range(5) for c in combinations((3, 5, 7, 9), j)}
    # Established relative plane groups at these three weights.
    relative = {24: (), 26: (), 30: (12,)}
    for k, n in ((13, 6), (14, 7), (16, 8)):
        for e in range(k - 2 * n + 1):
            r = 2 * n - 2 + e
            w = 2 * (2 * k - 3 - r)
            pairs = [
                (h, a, 6 + 2 * r - h - a)
                for h in range(2, e + 3)
                for a in sorted(frames)
                if 6 + 2 * r - h - a in relative[w]
            ]
            print("k N R w", k, n, r, w, "surviving (h,a,n)", pairs)
            assert not pairs


def main():
    for d in range(1, 161):
        for n in range(2, 41):
            multiplicity = sum((2 * i - d - 2) % n == 0 for i in range(d + 3))
            assert multiplicity == normal(d, n)
            assert multiplicity <= normal(d, 2 + n % 2)
    print("Normal multiplicities checked for 1<=d<=160 and 2<=N<=40")
    print(
        "Planar boundary pivots at m=4,...,16", [planar_check(m) for m in range(4, 17)]
    )
    for n, e in ((3, 1), (4, 1), (6, 1), (8, 1), (9, 1), (10, 1), (11, 2), (12, 3)):
        r = 2 * n - 2 + e
        _, _, ranks = dimensions(n, r, e + 4)
        for h in range(e + 3, len(ranks)):
            if ranks[h]:
                assert check(n, r, h) == (ranks[h], ranks[h])
    small_orders()
    print("k R_all R_diagonal N old_N")
    for k in (22, 24, 30, 40, 50, 100, 200, 500, 1000, 10000):
        a, b = index_bound(k, (2, 3)), index_bound(k, (0,))
        print(k, a, b, spectral_bound(k), k // 2)
        assert b <= a <= k - 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
