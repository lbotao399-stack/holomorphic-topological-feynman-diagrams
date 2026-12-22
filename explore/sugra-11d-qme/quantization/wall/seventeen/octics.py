"""Two octics at 17 letters. The hook uses x,y,z in this order."""

from fractions import Fraction
from itertools import product
from math import comb, prod


def choices(counts, r):
    for take in product(*(range(c + 1) for c in counts)):
        if sum(take) == r:
            yield take, prod(comb(x, i) for x, i in zip(counts, take))


def hook(b, first, fourth, p, q):
    # Pick p entries of the first row and q of the second. One of the
    # first-row entries must be the bracket. Omit its orientation factor 2.
    s = (1, 2, 3)
    t = (1, 5, 7)
    total = 0
    for j in range(b):
        # j of the b-1 pairs have Y in the first row.
        for w in range(3):
            # The bracket and the marked singleton are cyclically X,Y,Z.
            # With four rows, W is in the opposite row to the singleton.
            # It has to stay outside the hook, since s(W)=0 and t(W)=1.
            A = [7 - j - int(first or fourth), j, 0]
            B = [8 - (b - 1 - j) - int(not first or fourth), b - 1 - j, 0]
            (A if first else B)[w] += 1
            assert min(*A, *B) >= 0
            for a, c in choices(A, p - 1):
                for z, d in choices(B, q):
                    u = [v + h for v, h in zip(a, z)]
                    if not u[w]:
                        continue
                    v = [x + y - m for x, y, m in zip(A, B, u)]
                    k = u[w]
                    u[w] -= 1
                    total += (
                        (-1) ** j
                        * comb(b - 1, j)
                        * c
                        * d
                        * k
                        * prod(x**i for x, i in zip(s, u))
                        * prod(x**i for x, i in zip(t, v))
                    )
    return total


def projections(b, first, fourth):
    def pick(p, q):
        return Fraction(hook(b, first, fourth, p, q), comb(8, p) * comb(8, q))

    return pick(5, 5), 32400 * pick(8, 0) + Fraction(20160**2, 128) * 2 * pick(4, 4)


def check():
    for b in range(1, 8):
        a, c = projections(b, True, False)
        d, e = projections(b, False, False)
        det = a * e - c * d
        assert a and bool(det) == bool(b % 2)
        print((16 - b, b, 1), "columns", a, c, d, e, "det", det)
        a, c = projections(b, True, True)
        d, e = projections(b, False, True)
        assert a != d or c != e
        print((15 - b, b, 1, 1), "column", a - d, c - e)


if __name__ == "__main__":
    check()
