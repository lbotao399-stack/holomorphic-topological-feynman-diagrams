"""Count normalized mixed monomials by weights and check the rank replay."""

import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import accumulate, combinations
from pathlib import Path

# At T = 13 the largest relevant excess in these tests is 65. A partial
# product can have excess one higher before the single negative odd letter.
limit = 66
odd = [
    (2 * u + 4 * v - 7, u + 4 * v - 5)
    for u in range(2, 41)
    for v in range(20)
    if (u, v) != (2, 0) and 2 * u + 4 * v - 7 <= limit
]


@cache
def exterior():
    coefficients = [Counter() for _ in range(11)]
    coefficients[0][0, 0] = 1
    for e, s in odd:
        for q in reversed(range(10)):
            for (a, b), m in coefficients[q].items():
                if a + e <= limit:
                    coefficients[q + 1][a + e, b + s] += m
    return coefficients


@cache
def commuting(include_B):
    coefficients = Counter({(0, 0, 0): 1})
    for j, r in ((j, r) for j in range(18) for r in range(2, 36)):
        if (j, r) == (0, 2) or (not include_B and (j, r) == (0, 3)):
            continue
        e = 4 * j + 2 * r - 4
        extra = Counter()
        for (a, b, length), m in coefficients.items():
            for k in range(1, (limit - a) // e + 1):
                extra[a + e * k, b + (e + r) * k, length + k] += m
        coefficients.update(extra)
    return coefficients


@cache
def dimensions(n, h, p):
    result = [Counter() for _ in range(3)]
    for i in range(3):
        ext = exterior()[n - 3 + i]
        for (a, b, length), m in commuting(p == 1).items():
            count = ext[53 + h - i - a, 68 + 2 * p - b]
            if count:
                result[i][length] += m * count
    return result


def maximum(q, slope):
    return sum(sorted((2 * s - slope * e for e, s in odd), reverse=True)[:q])


def ranges():
    frames = {
        sum(c) for k in range(4) for c in combinations((5, 7, 9), k)
    } - {14, 16, 21}
    least = [0] + list(accumulate(sorted([-3] + [e for e, _ in odd])))
    assert least[15] == 67 > 48 + max(frames)
    poles = {}
    for n in range(9, 15):
        for h in sorted(frames):
            if (n + h) % 4 != 2 or least[n] > 48 + h:
                continue
            first = 140 - 5 * (52 + h) <= maximum(n - 2, 5)
            last = (maximum(n - 2, 4) + 4 * (52 + h) - 136) // 4
            if not first:
                assert last < 2
                continue
            poles[n, h] = max(last, 1)
    assert poles == {(9, 5): 10, (9, 9): 14, (10, 0): 1, (10, 12): 13, (11, 7): 3}
    return poles


def check(path):
    pending = {}
    poles = ranges()
    for (n, h), last in poles.items():
        for p in range(1, last + 1):
            pending[n, h, p] = set(dimensions(n, h, p)[1])
    totals = defaultdict(Counter)
    lines = iter(Path(path).read_text().splitlines())
    for header in lines:
        tag, n, h, p, lo, hi, mode = header.split()
        assert tag == 'run' and mode in ('linear', 'leading')
        n, h, p, lo, hi = map(int, (n, h, p, lo, hi))
        t, q, a, b, c, i, o, free, x, y, gap = map(int, next(lines).split())
        assert (t, q) == (13, n - 1)
        assert i + o + free == b and x + y == free and gap == 0
        dims = dimensions(n, h, p)
        lengths = range(lo, hi + 1)
        assert [sum(v[l] for l in lengths) for v in dims] == [a, b, c]
        incoming = outgoing = 0
        for l in lengths:
            if not dims[1][l]:
                continue
            pending[n, h, p].remove(l)
            tag, *row = next(lines).split()
            assert tag == 'level'
            shift, m, u, v, gap = map(int, row)
            assert shift == l - p and m == dims[1][l]
            assert gap == 0 and u + v == m
            incoming += u
            outgoing += v
        assert incoming == i + x and outgoing == o + y
        totals[n, h].update(middle=b, incoming=incoming, outgoing=outgoing)
    assert all(not s for s in pending.values())
    for (n, h), d in sorted(totals.items()):
        print("tail", n, h, poles[n, h], d["middle"], d["incoming"], d["outgoing"])
    print("total", sum(d["middle"] for d in totals.values()))


if __name__ == "__main__":
    check(sys.argv[1])
