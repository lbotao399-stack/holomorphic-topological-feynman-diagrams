"""Refined fixed-position estimate with all ternary subdivision moments."""

from math import comb
from itertools import combinations, permutations
from tempfile import TemporaryDirectory
from pathlib import Path
import json, subprocess
from tri import sign, tri
from static import structure
from envelope import mean
import marked

from fractions import Fraction as F
from functools import cache


@cache
def trees(n):
    if not n:
        return ((),)
    return tuple(
        (a, b, c)
        for i in range(n)
        for j in range(n - i)
        for a in trees(i)
        for b in trees(j)
        for c in trees(n - i - j - 1)
    )


@cache
def size(t):
    return 1 + sum(map(size, t)) if t else 0


@cache
def code(t):
    if not t:
        return 0
    i, j, k = t
    return (
        1
        + 2 * code(i)
        + (code(j) << (3 * size(i) + 2))
        + (code(k) << (3 * size(i) + 3 * size(j) + 3))
    )


@cache
def pr(t):
    if not t:
        return F(1)
    i, j, k = t
    return F(2, size(t) * (size(t) + 1)) * pr(i) * pr(j) * pr(k)


@cache
def perm(t, p):
    if not t:
        return t
    return tuple(perm(t[i], p) for i in p)


@cache
def can(t):
    return min(perm(t, p) for p in permutations(range(3)))


HERE = Path(__file__).resolve().parent


def placements(h):
    finite = tuple(combinations(range(h + 2), 3))
    # C at upward infinity. All orientations involving C are fixed by rank.
    for t in tri(h):
        _, marks = structure(t)
        if not marks:
            continue
        need = []
        rest = []
        for a in t:
            if 2 not in a:
                rest.append(a)
                continue
            while a[-1] != 2:
                a = a[1:] + a[:1]
            need.append(a[:2])
        for p in permutations(range(1, h + 1)):
            order = (0, h + 1, h + 2, *p)
            if any(order[i] >= order[j] for i, j in need):
                continue
            spec = []
            for i, j, k in rest:
                b = (order[i], order[j], order[k])
                spec.append(sign(b) * (finite.index(tuple(sorted(b))) + 1))
            yield len(marks), spec


def laws(h):
    return [
        comb(3, a) * comb(h, 3 - a) * comb(h - 3 + a, k) * mean(a, k)
        for a in range(3)
        for k in range(1, h - 2 + a)
        if (a, k) != (2, 1)
    ]


def lists(h):
    triples = list(combinations(range(h + 2), 3))
    prev = [
        [
            triples.index((a, b, c))
            for r in range(i)
            for a, b, c in ((r, i, j), (r, i, k), (r, j, k))
        ]
        for i, j, k in triples
    ]

    def gen(l, s):
        if l == len(triples):
            yield s
            return
        i, j, k = triples[l]
        for b in ((0,) if i == 0 and k == h + 1 else (0, 1)):
            a = prev[l]
            if any(
                (s[x] != s[y]) + (s[y] != s[z]) + (s[z] != b) > 1
                for x, y, z in zip(a[::3], a[1::3], a[2::3])
            ):
                continue
            yield from gen(l + 1, s + (b,))

    for s in gen(0, ()):
        yield tuple(s)


def details(h, s):
    triples = list(combinations(range(h + 2), 3))
    interiors = range(1, h + 1)

    def ccw(a, b, c):
        w = (a, b, c)
        return int(max(w) == h + 2 or s[triples.index(tuple(sorted(w)))]) ^ (sign(w) < 0)

    def inside(x, y, z, t):
        if not ccw(x, y, z):
            x, y = y, x
        return ccw(x, y, t) and ccw(y, z, t) and ccw(z, x, t)

    data = []
    for k in range(3):
        nums = []
        for z in combinations(range(h + 3), 3):
            if sum(i not in interiors for i in z) != k:
                continue
            nums.append(sum(inside(*z, t) for t in interiors if t not in z))
        for r in range(1, h - 3 + k + 1):
            if (k, r) != (2, 1):
                data.append(sum(comb(v, r) for v in nums))

    return data


def fourth():
    rows = list(placements(4))
    coeff = [3, 6, 3, -4, 4]
    n = cnt = 0
    for s in lists(4):
        value = sum(w for w, tests in rows if all(s[abs(x) - 1] == int(x > 0) for x in tests))
        price = 7 + sum(x * y for x, y in zip(coeff, details(4, s), strict=True))
        assert value <= price
        n += 1
        cnt += int(value == price)
    total = 7 + sum(x * y for x, y in zip(coeff, laws(4), strict=True))
    assert total == F(461, 20)
    return total / (16 * 24), n, cnt


def solve():
    four, patterns, tight = fourth()
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    assert len(shapes) == 1428 and len(reps) == 244
    costs = list(map(int, (HERE / "ternary.txt").read_text().split()))
    rank, areas, trees_cost = (
        costs[:720],
        costs[720:731],
        dict(zip(reps, costs[731:], strict=True)),
    )
    assert sum(pr(t) for t in shapes) == 1
    tree_avg = 720 * sum(pr(t) * trees_cost[can(t)] for t in shapes)
    face_avg = sum(c * x for c, x in zip(areas, laws(6), strict=True))
    rank_avg = F(sum(rank), 720)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "ternary"
        inp = Path(temp) / "orders.txt"
        with inp.open("w") as out:
            print(*rank, *areas, file=out)
            for t in shapes:
                print(code(t), trees_cost[can(t)], file=out)
            count = 0
            for w, rows in placements(6):
                print(w, *rows, 0, file=out)
                count += 1
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-ftrapv", str(HERE / "ternary.cpp"), "-o", str(exe)],
            check=True,
        )
        with inp.open() as stream:
            n, orbits, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert n == count == 240260 and orbits == 55239
    six = (tree_avg + face_avg + rank_avg + F(gap, 6)) / (10000 * 64 * 720)
    assert 0 < six < F(13, 10000)
    a, b = map(F, json.loads((HERE / "low.json").read_text())["A4"])

    def arc(p, r):
        return sum(F((-1) ** j, (2 * j + 1) * p ** (2 * j + 1)) for j in range(r))

    lo = 16 * arc(5, 12) - 4 * arc(239, 5)
    hi = 16 * arc(5, 13) - 4 * arc(239, 4)
    l, u = sorted([a + b * x * x for x in (lo, hi)])
    assert l > 0
    one = marked.run()
    assert one == json.loads((HERE / "marked.json").read_text())
    a2, a4, a22 = (F(one[t]) for t in ("S2", "S4", "S22"))
    D4low = (4 * l + a2 / 40) * F(5, 9) - four * F(4, 9)
    D4high = (4 * u + a2 / 40) * F(5, 9) + four * F(4, 9)
    common = -F(1, 40 * 384) - F(1, 46080) + a22 / 9600
    lower = -six - D4high / 240 + u * a4 / 6 - u / 8 + common
    upper = six - D4low / 240 + l * a4 / 6 - l / 8 + common
    assert -F(1, 696) < lower < upper < F(1, 829)
    return dict(
        four_patterns=patterns,
        four_tight=tight,
        four_mass=str(four),
        six_assignments=n,
        orbits=orbits,
        tree_orbits=len(reps),
        gap=gap,
        prices=[str(rank_avg), str(face_avg), str(tree_avg)],
        six_over_six=str(six),
        lower_floor_1e12=int(lower * 10**12 // 1),
        upper_floor_1e12=int(upper * 10**12 // 1),
    )


if __name__ == "__main__":
    print(json.dumps(solve(), indent=2))
