"""Branching over external metrics in the last two colour tests."""

import sys
from functools import cache
from math import factorial, prod
from pathlib import Path

here = Path(__file__).resolve().parent
wall = here.parent
sys.path.insert(0, str(wall / "old18"))
import counts as old

from shear8 import corners, one, partitions, scalar, transpose

k = old.k
omit = {(16 - i, i, 1, 1, 1, 1) for i in range(4, 9)}
support = {
    20: {s for s in partitions(20) if one(s) and not scalar(s)} - omit,
    21: {s for s in partitions(21) if scalar(s)} - {(21,), (20, 1), (19, 2)},
}
assert __debug__ and [len(v) for v in support.values()] == [52, 39]
assert [max((s + (0, 0))[2] for s in v) for v in support.values()] == [3, 2]


@cache
def subshapes(s, n):
    if sum(s) == n:
        return {s}
    return set.union(*(subshapes(t, n) for t in corners(s)))


def strip(s, t):
    size = sum(s) - sum(t)
    if size == 2:
        s, t = transpose(s), transpose(t)
    if size <= 3:
        return all(i - j <= 1 for i, j in zip(s, t + (0,) * size))
    return True


@cache
def internal(q, n):
    return {t for s in support[q] for t in subshapes(s, n) if strip(s, t)}


@cache
def character(x, n):
    return k.char(lambda p: k.extra(x, p), n)


def required(q, n, x):
    m = character(x, n)
    return {k.label(s): m[s] for s in internal(q, n) if m[s]}


def prior(file, needed, slots=None):
    for row in (wall / file).read_text().splitlines():
        t = row.split()
        if slots is not None and t.pop(0) != str(slots):
            continue
        if t[0] in needed:
            assert needed.pop(t[0]) == int(t[1])
    assert not needed


for q in (20, 21):
    for n in range(15, q - 1):
        d = required(q, n, (5, 5, 5))
        if d:
            print(q, n, "three rows", sorted(d.items()))
            assert n == q - 2
            prior("triples/columns.txt" if n == 18 else "lower19/three.txt", d)
    assert (10, 4, 1, 1, 1) not in internal(q, 17)
    for s in internal(q, q - 2):
        assert prod(factorial(i) for i in transpose(s)) <= 120960
    assert max(map(len, support[q])) <= 8

d = required(21, 18, (10, 4))
print("length-three external metric", len(d), "types", sum(d.values()), "copies")
prior("h1/columns.txt", d, 14)
for x, filename in [((10, 4), "pairs.txt"), ((6, 6), "sixes.txt")]:
    need = {}
    for n in ([18, 19] if x[0] == 10 else [19]):
        d = required(n + 2, n, x)
        print(n, *x, len(d), "types", sum(d.values()), "copies")
        need.update(d)
    for row in (here / filename).read_text().splitlines():
        r, name, t, a, b, u, c, e, v, f, g, h, *cols = row.split()
        assert int(r) == sum(x) and int(t) == len(cols) == need.pop(name)
        assert (v == "0") if r == "12" else (h == "0")
    assert not need
assert not k.char(lambda p: k.cyclic(12, p), 14)[10, 4]
assert not k.char(lambda p: k.cyclic(10, p), 12)[6, 6]
