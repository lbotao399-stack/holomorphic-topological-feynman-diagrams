"""Counts for the full determinant-nine four-spinor source."""

from itertools import product
from math import comb, factorial

assert __debug__


def input_profiles():
    for h in range(6, 21):
        for b, c, s, r in product(range(5), range(2), range(7), range(4)):
            if (b + c) % 2 != 1 or h + 3*b + 5*c + 2*s + 4*r != 20:
                continue
            yield h, b, c, s, r


inputs = list(input_profiles())
assert all(h % 2 and b + c in (1, 3) for h, b, c, s, r in inputs)
remove = [x for x in inputs if x[1] + x[2] > 1 and x[4]]
assert remove == [(7, 3, 0, 0, 1)]
print("two-spinor input profiles", len(inputs), "separate removal", remove)
for h, b, c, s, r in inputs:
    if (h, b, c, s, r) in remove:
        continue
    blocks = b + c - 1 + 2
    assert blocks <= 4
    # Cutting a word, after projecting to the surviving spinor symbol.
    for m in range(7):
        assert blocks + 5 < 17 - m
    if r:
        blocks = b + c + 1
        assert blocks <= 2
        for m in range(blocks + 6):
            assert m <= 8 and blocks + 5 < 17 - m
for a in range(4):
    for b in range(a + 1):
        assert factorial(a) // factorial(b) == comb(a, b) * factorial(a - b)
print("principal-part factorials and both auxiliary-label bounds passed")


def local_profiles(q):
    # Active singletons, all doubletons, triples on three axes,
    # quadruples, quintuples on three axes and the two old currents.
    for x, d, t0, t1, t2 in product(range(6), range(7), *[range(5)] * 3):
        rem = q - x - 2*d - 3*(t0 + t1 + t2)
        if rem < 0:
            continue
        for f0, f1, f2 in product(range(2), repeat=3):
            odd = (x + t0 + f0, t1 + f1, t2 + f2)
            if any((a - q) % 2 for a in odd):
                continue
            rest = rem - 5*(f0 + f1 + f2)
            if rest < 0:
                continue
            for v in range(rest // 4 + 1):
                num = rest - 4*v
                if num % 2:
                    continue
                y = d + v
                p = y + sum(odd)
                if p < 7:
                    continue
                for r in range(num // 4 + 1):
                    s = num // 2 - 2*r
                    yield p, x, d, t0, t1, t2, v, f0, f1, f2, s, r


extras = set()
for h in range(6, 20):
    q = 19 - h
    profiles = list(local_profiles(q))
    assert 1 + max(0, (q - 1) // 3) <= 5  # torsion
    for row in profiles:
        p, x, d, t0, t1, t2, v, f0, f1, f2, s, r = row
        assert h <= 9
        assert p <= 8
        width = p - x + (x > 0)
        if h == 6:
            if s + r:
                assert (x, t1, t2, s, r) == (5, 1, 1, 1, 0)
                assert width + 1 <= 4
            assert 2*(s + r) + p + 5 + d + v <= 14
            if 2*(s + r) + p + 5 + d + v >= 13:
                assert (t1, t2, v, t0, f0, f1, f2, r) == (1,1,0,0,0,0,0,0)
                extras.add((p, x, d, s, p-7))
        elif h == 7:
            if s + r:
                assert (s, r) == (1, 0) and width <= 4
            else:
                assert q // 3 <= 4
        elif h == 8:
            assert not s + r and width <= 3
        else:
            assert not s + r and width <= 4
    if profiles:
        print("h", h, "q", q, "profiles", len(profiles),
              "paths", sorted({row[0] for row in profiles}))
print("h >= 10 profiles 0")
assert extras == {(7,3,2,0,0), (7,5,0,1,0), (8,5,1,0,1)}
print("possible nine-cycle inputs (p, x, doubletons, D, j)", sorted(extras))

tested = 0
for p, u in product(range(14), range(65)):
    # Above j=p+u, the bound only improves.
    for j in range(max(0, p+u-6), p+u+1):
        for first in range(0, 11, 2):
            m = 17 - p + j - first//2
            assert m - u >= 6
            assert m - u >= 7 or (m-u) % 2 == 0
            tested += 1
print("transverse-order residue bounds", tested)
pairs = [(w, i, k) for w in (7, 8)
         for i, k in product((2, 6, 10), repeat=2)
         if i + k == 2*(17-w)]
assert pairs == [(7, 10, 10)]
print("high uncut pair (grade, first degree, second degree)", pairs)
