"""Integer checks of the punctured overlap calculation, including the
orientation of all ten connecting arrows on a Koszul test complex.
"""

from collections import Counter
from itertools import product
from math import comb

D = 10
ALL = (1 << D) - 1


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def sign(mask, bit):
    return (-1) ** (mask & (bit - 1)).bit_count()


def coboundary(mask):
    # The empty set is included for the augmented complex.
    for bit in bits(ALL ^ mask):
        yield mask | bit, sign(mask, bit)


def homotopy(mask, negative):
    # Remove the least coordinate outside the negative support.
    bits_left = ALL ^ negative
    first = bits_left & -bits_left
    if first & mask:
        yield mask ^ first, sign(mask, first)


def cech():
    checked = 0
    for mask in range(ALL + 1):
        negative = mask
        while True:
            out = Counter()
            for m, a in coboundary(mask):
                for k, b in homotopy(m, negative):
                    out[k] += a * b
            for m, a in homotopy(mask, negative):
                for k, b in coboundary(m):
                    out[k] += a * b
            expected = {} if negative == ALL else {mask: 1}
            assert {k: x for k, x in out.items() if x} == expected
            checked += 1
            if not negative:
                break
            negative = (negative - 1) & mask
    assert checked == 3**D
    print("augmented Cech homotopy identities", checked)


def clean(coeff):
    return {k: v for k, v in coeff.items() if v}


def connect():
    # On e_I/f_N in the open set U_J, multiply by sum_i f_i e_i.
    # Throughout this connecting calculation I and N are complements.
    # Index entries by (open mask, exterior mask).
    cur = {(ALL, 0): 1}
    counts = []
    for p in range(9, -1, -1):
        counts.append(len(cur))
        rhs = Counter()
        for (mask, ext), c in cur.items():
            for bit in bits(ALL ^ ext):
                rhs[mask, ext | bit] += (-1) ** (p + 1) * sign(ext, bit) * c
        nxt = Counter()
        for (mask, ext), c in rhs.items():
            for k, h in homotopy(mask, ALL ^ ext):
                nxt[k, ext] += h * c
        got = Counter()
        for (mask, ext), c in nxt.items():
            for k, d in coboundary(mask):
                got[k, ext] += c * d
        assert clean(got) == clean(rhs)
        cur = clean(nxt)
    # The final step solves delta(next) = -Q(cur), so change that last sign.
    d10 = -cur[0, ALL]
    assert cur == {(0, ALL): 1}
    assert counts == [comb(D, j) for j in range(D)]
    print("Koszul test, overlap sizes", counts, "d10 on ordered volume", d10)


def horizontal():
    # Each tuple records the remaining Koszul index and internal degree
    # shift in jet derivatives plus exterior degree. The untruncated
    # form and the potential each map by one momentum.
    positive = set()
    for i in range(1, 6):
        for v, n in product(range(6), repeat=2):
            for path in product((1, 2), repeat=n):
                end = i + 4 * v + sum(path)
                if end > 5:
                    continue
                degree = end - 4 * v - 2 * path.count(2)
                if 2 in path:
                    assert degree - i < n  # impossible on differentiated slots
                    continue
                assert degree == i + n
                cost = 2 * (degree - i) - v + i
                positive.add((i, v, n, cost))
    assert all(i + 4 * v + n <= 5 for i, v, n, _ in positive)
    assert max(t[-1] for t in positive) == 9
    print("possible positive horizontal profiles", len(positive), "maximum cost", 9)


def partitions(n, k, lower=1):
    if not k:
        if n == 0:
            yield ()
        return
    for first in range(lower, n // k + 1):
        for tail in partitions(n - first, k - 1, first):
            yield (first, *tail)


def jets():
    # s translations, b extra poles, m positive jets. Even principal
    # weights select vectors and odd weights select two-forms.
    profiles = Counter()
    vectors, forms = set(), set()
    for s, b in product(range(6), range(16)):
        m = 15 + b - s
        for word in partitions(5 + 2 * s - b, m):
            x = sum(j % 2 == 0 for j in word)
            v = s + x
            assert (6 - v) % 2 == 0
            coupling = (6 - v) // 2
            assert -2 <= coupling <= 1
            profiles[s, b, x, coupling] += 1
            for j in word:
                if j % 2:
                    forms.add((b, (j + 1) // 2))
                else:
                    vectors.add((b, (j + 2) // 2))
    assert max(j + b for b, j in vectors) == 4
    assert max(j + b for b, j in forms) == 3
    assert {k[:3] for k in profiles} == {
        (4, 0, 0),
        (4, 0, 2),
        (4, 1, 0),
        (5, 0, 1),
        (5, 0, 3),
        (5, 0, 5),
        (5, 1, 1),
        (5, 1, 3),
        (5, 2, 1),
    }
    print("s b positive-vectors coupling-power jet-order-partitions")
    for key in sorted(profiles):
        print(*key, profiles[key])
    for p in range(10):
        for v in range(15 - p):
            if (9 - p - v) % 2:
                assert (10 - p - v) // 2 >= -2
                if p == 9:
                    assert (10 - p - v) // 2 <= 0
    print("strict integrated coupling range", -2, 5)
    print("all-negative extra pole multiplicities", [comb(9 + b, 9) for b in range(3)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions")
    cech()
    connect()
    horizontal()
    jets()
