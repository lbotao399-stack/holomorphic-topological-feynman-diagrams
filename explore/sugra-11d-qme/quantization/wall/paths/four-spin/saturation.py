"""Exact first-cap ranks on sixteen open first jets. See saturation.md."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations


def words():
    for length in range(1, 6):
        for slots in combinations(range(5), length):
            for pair in ((0, 0), (0, 1), (1, 1)) if length % 2 else ((0, 1),):
                yield slots, pair


columns = tuple(words())
full = tuple(x for x in columns if 0 in x[0])
missing = tuple(x for x in columns if 0 not in x[0])


def monomials(w, start=0):
    if not any(w):
        yield ()
        return
    for k, x in enumerate(full[start:], start):
        u, _ = x
        v = tuple(a - (i in u) for i, a in enumerate(w))
        if min(v) >= 0 and max(v) == v[0]:
            for tail in monomials(v, k + len(u) % 2):
                yield tuple(sorted((x,) + tail))


def orientations(x):
    slots, (i, j) = x
    yield i, j, 1
    yield j, i, (-1) ** (len(slots) + 1)


def join(x, y):
    u, _ = x
    v, _ = y
    if set(u).intersection(v):
        return
    slots = tuple(sorted(u + v))
    sign = (-1) ** sum(i > j for i in u for j in v)
    for i, j, g in orientations(x):
        for k, h, f in orientations(y):
            if j == k or (i == h and len(slots) % 2 == 0):
                continue
            ends = tuple(sorted((i, h)))
            flip = -1 if i > h and len(slots) % 2 == 0 else 1
            yield (slots, ends), sign * g * f * (k - j) * flip


@cache
def decompositions():
    out = defaultdict(lambda: defaultdict(int))
    for x in full:
        for y in missing:
            for z, t in join(x, y):
                out[z][x, y] += t
    return out


def parity(x):
    return len(x[0]) % 2


def sign(s):
    odd = [x for x in s if parity(x)]
    return (-1) ** sum(x > y for j, x in enumerate(odd) for y in odd[j + 1 :])


def dual_cap(s):
    out = {}
    for z in set(s):
        rest = list(s)
        rest.remove(z)
        for (x, y), c in decompositions()[z].items():
            if not c or (parity(x) and x in rest):
                continue
            pre = [x, y] + rest
            key = tuple(sorted(pre))
            t = c * pre.count(x) * sign(pre) * sign([z] + rest)
            out[key] = out.get(key, 0) + t
    return {k: v for k, v in out.items() if v}


def pivot(a, rows):
    while a:
        i = max(a)
        if i not in rows:
            rows[i] = {j: Fraction(x, a[i]) for j, x in a.items()}
            return
        t = a[i]
        for j, x in rows[i].items():
            a[j] = a.get(j, 0) - t * x
            if not a[j]:
                del a[j]


def check(w):
    rows = defaultdict(dict)
    size = defaultdict(int)
    for s in monomials(w):
        b = sum(1 - i - j for _, (i, j) in s)
        if b < 0:
            continue
        size[b] += 1
        pivot(dual_cap(s), rows[b])
    print("spatial weight", w)
    residual = []
    for b in sorted(size):
        rank = len(rows[b])
        residual.append(size[b] - rank)
        print(" weight", b, "input", size[b], "rank", rank, "cokernel", residual[-1])
    return residual


if __name__ == "__main__":
    assert check((8, 2, 2, 2, 2)) == [5, 5, 1, 1]
    assert check((8, 3, 2, 2, 1)) == [1, 1, 0, 0]
