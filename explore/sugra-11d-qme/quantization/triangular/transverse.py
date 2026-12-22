"""Determinant-four transverse character, grouped by the positive orders and the mark."""

from itertools import permutations
from collections import Counter, defaultdict


def levels(maxdeg):
    C = defaultdict(Counter)
    C[0, 0][(0, 0, 0)] = 1
    for h in range(1, maxdeg + 1):
        d = h + 1
        for i in range(d + 1):
            for j in range(d - i + 1):
                c = i, j, d - i - j
                for k in range(3):
                    if k == 2 and c[k]:
                        continue
                    v = tuple(int(s == k) - q for s, q in enumerate(c))
                    for r in range(maxdeg, h - 1, -1):
                        for n in range(1, r + 1):
                            src = C[r - h, n - 1]
                            dst = C[r, n]
                            for (a, b, c0), j0 in src.items():
                                dst[a + v[0], b + v[1], c0 + v[2]] += j0
    return C


def count(tab, s, l=4):
    high = (s - l, -l, -l)
    d = 3 * l - s
    vec = []
    for q in range(1, 3 * l):
        mult = 0
        for p in permutations((2, 1, 0)):
            z = tuple(v + 2 - i - p[i] for i, v in enumerate(high))
            sig = (-1) ** sum(i < j for k, i in enumerate(p) for j in p[k + 1 :])
            mult += sig * tab[d, q][z]
        vec.append(mult)
    return vec


def profiles(maxdeg):
    C = defaultdict(Counter)
    C[()][(0, 0, 0)] = 1
    for h in range(1, maxdeg + 1):
        d = h + 1
        for i in range(d + 1):
            for j in range(d - i + 1):
                c = i, j, d - i - j
                for k in range(3):
                    if k == 2 and c[k]:
                        continue
                    v = tuple(int(s == k) - q for s, q in enumerate(c))
                    for prof in sorted(list(C), key=lambda z: -sum(z)):
                        if sum(prof) + h > maxdeg:
                            continue
                        src = C[prof]
                        dst = C[prof + (h,)]
                        for (a, b, c0), j0 in src.items():
                            dst[a + v[0], b + v[1], c0 + v[2]] += j0
    return C


def pmult(tab, s, l=4):
    high = (s - l, -l, -l)
    d = 3 * l - s
    for prof, char in tab.items():
        if sum(prof) != d:
            continue
        mult = 0
        for p in permutations((2, 1, 0)):
            z = tuple(v + 2 - i - p[i] for i, v in enumerate(high))
            sig = (-1) ** sum(i < j for k, i in enumerate(p) for j in p[k + 1 :])
            mult += sig * char[z]
        if mult:
            yield prof, mult, char[high]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions.")
    T = profiles(11)
    U = levels(11)
    total = Counter()
    for s in range(1, 7):
        dim = Counter()
        for prof, m, n in pmult(T, s):
            q = len(prof)
            if q in (6, 7, 8):
                assert m > 0
                print(s, "".join(map(str, prof)), m)
                dim[q] += m
                total[q] += m
        assert [dim[i] for i in (6, 7, 8)] == count(U, s)[5:8]
    assert total == {6: 2437, 7: 2109, 8: 994}
