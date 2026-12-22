"""Transport-compatible trace comparison at determinant order seven."""

import sys
from collections import Counter
from functools import cache
from itertools import permutations
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import characters as c  # noqa: E402
from cubic import excluded, tests  # noqa: E402
from straighten import shear  # noqa: E402


@cache
def strip(a, n):
    def walk(i, left, row):
        if i == len(a):
            if i == 0 or left <= a[-1]:
                yield row + ((left,) if left else ())
            return
        for j in range(1 + min(left, a[i - 1] - a[i] if i else left)):
            yield from walk(i + 1, left - j, row + (a[i] + j,))

    return tuple(walk(0, n, ()))


@cache
def product_h(counts):
    if not counts:
        return Counter({(): 1})
    d = Counter()
    for a, z in product_h(counts[:-1]).items():
        for b in strip(a, counts[-1]):
            d[b] += z
    return d


@cache
def placements(counts):
    # Place unordered pairs of balls in buckets of the prescribed capacities.
    if not counts:
        return Counter({(): 1})
    if len(counts) == 1:
        return Counter({(counts[0] // 2,): 1}) if counts[0] % 2 == 0 else Counter()
    n = counts[-1]

    def distribute(i, rest, s):
        if i == len(counts) - 1:
            if rest % 2 == 0:
                yield s + (rest // 2,)
            return
        for j in range(min(counts[i], rest) + 1):
            yield from distribute(i + 1, rest - j, s + (j,))

    d = Counter()
    for row in distribute(0, n, ()):
        rem = tuple(
            sorted((x - y for x, y in zip(counts[:-1], row) if x > y), reverse=True)
        )
        for a, multiplicity in placements(rem).items():
            d[tuple(sorted(a + tuple(i for i in row if i), reverse=True))] += (
                multiplicity
            )
    return d


@cache
def content(shape):
    rows = Counter()
    for p in permutations(range(len(shape))):
        s = tuple(a + p[i] - i for i, a in enumerate(shape))
        if min(s) < 0:
            continue
        sign = (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])
        rows[tuple(sorted((x for x in s if x), reverse=True))] += sign
    middle = Counter()
    for r, x in rows.items():
        if x:
            for a, z in placements(r).items():
                middle[a] += x * z
    d = Counter()
    for a, x in middle.items():
        if x:
            for s, z in product_h(a).items():
                d[s] += x * z
    assert min(d.values(), default=0) >= 0
    return +d


def keep(s):
    return shear(s, 7) and not any(excluded(*x) for x in tests(s, 7))


def transpose(s):
    return tuple(sum(r > i for r in s) for i in range(max(s)))


def colour19():
    d = Counter()
    for shape in ((19, 19), (18, 18, 1, 1), (17, 17, 2, 2), (17, 17, 1, 1, 1, 1)):
        d.update(content(shape))
    print("K19", len(d), sum(d.values()), c.size(d))
    return d


def metric19():
    d = Counter()
    for s in c.descriptor(17):
        d.update(strip(s, 2))
    return d


def metric20():
    d = Counter()
    for s in c.descriptor(17):
        d.update(transpose(t) for t in strip(transpose(s), 3))
    for s, r in (c.char(c.model, 18) - Counter({s: 1 for s in c.even})).items():
        for t in strip(s, 2):
            d[t] += r
    return d


def four():
    coefficients = {}
    for slot in ((3, 1, 1, 1), (2, 2, 1, 1)):

        def action(p, slot=slot):
            return c.schur_lie(slot, p[1:]) if p[0] == 1 else 0

        for t, r in c.char(action, 9).items():
            coefficients[slot, c.label(t)] = r
    print("four-row action", len(coefficients), sum(coefficients.values()))
    for line in (HERE / "four.txt").read_text().splitlines():
        a, b, x, n, shape, count, rank, *cols = line.split()
        assert int(n) == 9 and int(count) == int(rank) == len(cols)
        assert coefficients.pop(((int(a), int(b), int(x), 1), shape)) == len(cols)
    assert not coefficients


def fixed(q, d):
    e = {c.label(s): r for s, r in d.items()}
    print(q, "tested", len(d), sum(d.values()), c.size(d))
    for line in (HERE / f"iterated{q}.txt").read_text().splitlines():
        name, r, *cols = line.split()
        assert e.pop(name) == int(r) == len(cols)
    assert not e


def main():
    four()
    for q in (19, 20, 21):
        allowed = [s[::-1] for s in c.parts(q) if keep(s[::-1])]
        print(
            q,
            "transport candidates",
            len(allowed),
            "maximum height",
            max(map(len, allowed)),
        )
        assert all(len(s) <= 7 for s in allowed)
    k = colour19()
    m = c.char(c.model, 19)
    t = metric19()
    assert not m + t - k
    assert all(not keep(s) for s in k - m - t)
    surviving = {s: k[s] for s in k if keep(s) and t[s]}
    for s in sorted(surviving, reverse=True):
        print(s, m[s], t[s], k[s])
    fixed(19, surviving)
    z = c.char(c.model, 20) + metric20()
    fixed(20, {s: r for s, r in z.items() if keep(s)})


if __name__ == "__main__":
    main()
