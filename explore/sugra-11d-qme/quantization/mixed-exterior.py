"""Pole-wise scalar tests on the first open at the seventh order."""

import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

q = run_path(str(Path(__file__).with_name("mixed-regular.py")))
X = (2, 0)
B = (0, 3)


def key(t):
    ex, mon, _ = t
    opts = [(2 * p + 4 * s - 7, p + 4 * s - 5, 1, p, s) for p, s in ex] + [
        (4 * j + 2 * r - 4, 4 * j + 3 * r - 4, 0, j, r) for j, r in mon
    ]
    return len(mon), sorted(opts)


def create(T, n, p, h=0):
    """Enumerate neighboring exterior counts in the normalized pole test."""
    e = 4 * T + h
    s = 5 * T + 3 + 2 * p
    letters = q["letters"](e + 2)
    exs = sorted((E, S, key) for E, S, odd, key in letters if odd and key != X)
    cms = sorted(
        (E, S, key) for E, S, odd, key in letters if not odd and (p == 1 or key != B)
    )
    ev = defaultdict(list)

    def comm(i, E, S, Y):
        ev[E, S].append(tuple(sorted(Y)))
        for j in range(i, len(cms)):
            e0, s0, k = cms[j]
            if E + e0 > e + 2:
                break
            comm(j, E + e0, S + s0, Y + (k,))

    comm(0, 0, 0, ())

    @cache
    def maxscore(i, N, lim):
        return sum(sorted([2 * y - lim * x for x, y, _ in exs[i:]], reverse=True)[:N])

    def ext(i, E, S, N, Z):
        if N == 0:
            for mon in ev.get((E, S), ()):
                yield tuple(sorted(Z)), mon, 0
            return
        if N > len(exs) - i or E < sum(r[0] for r in exs[i : i + N]):
            return
        lim = 5 if p == 1 else 4
        if 2 * S > lim * E + max(0, maxscore(i, N, lim)):
            return
        for j in range(i, len(exs)):
            e0, s0, k = exs[j]
            if N * e0 > E:
                break
            yield from ext(j + 1, E - e0, S - s0, N - 1, Z + (k,))

    spaces = [sorted(ext(0, e - d, s, n + d - 1, ()), key=key) for d in (-1, 0, 1)]
    return spaces


@cache
def filtered(key, odd, p, higher):
    output = []
    if not higher:
        if odd:
            a, b = key
            for i, j in product(range(2, a), range(b + 2)):
                u, v = a + 1 - i, b + 1 - j
                if (i, j) < (u, v) and (i, j) != X and i * v != j * u:
                    output.append((((i, j), (u, v)), (), (i * v - j * u) % 1009))
        else:
            j, r = key
            for u in range(2, j + 3):
                for v in range(j - u + 3):
                    if (u, v) == X:
                        continue
                    to = (j + 2 - u - v, r + u - 1)
                    if p > 1 and to == B:
                        continue
                    output.append(
                        (((u, v),), (to,), -q["action"](u, v, to[1], sum(to)))
                    )
        return output
    src = q["d_odd"] if odd else q["d_even"]
    for ext, mon, k in src(*key):
        if X in ext or (0, 2) in mon or p > 1 and B in mon:
            continue
        output.append((ext, mon, k))
    return output


def d(t, p, higher):
    ext, mon, _ = t
    out = defaultdict(int)
    sign = 1
    for i, b in enumerate(ext):
        for c, y, k in filtered(b, True, p, higher):
            v, s = q["reorder"](ext[:i] + c + ext[i + 1 :])
            if v:
                out[s, tuple(sorted(mon + y)), 0] += v * k * sign
        sign *= -1
    for b, count in Counter(mon).items():
        i = mon.index(b)
        for c, y, k in filtered(b, False, p, higher):
            v, s = q["reorder"](c + ext)
            if v:
                out[s, tuple(sorted(mon[:i] + mon[i + 1 :] + y)), 0] += v * k * count
    return {t: v % 1009 for t, v in out.items() if v % 1009}


def dump(T, n, p, h=0, mode=0):
    """Mode 0 is linear. Modes 1 and 2 split at commuting degree six."""
    spaces = create(T, n, p, h)
    write = q["write"]
    if mode == 1:
        spaces = [[t for t in s if len(t[1]) < 6] for s in spaces]
    if mode == 2:
        spaces = [[t for t in s if len(t[1]) >= 6] for s in spaces]

    def deg(t):
        return len(t[1]) if not mode else 16 * len(t[1]) + t[1].count(B)

    spaces = [sorted(s, key=deg) for s in spaces]
    assert not mode or all(len(t[1]) < 16 for s in spaces for t in s)
    limit = max(deg(t) for s in spaces for t in s)
    write([q["MOD"], T, n, limit, 0, *map(len, spaces)])
    for s in spaces:
        write(map(deg, s))
    for src, dst in pairwise(spaces):
        where = {t: i for i, t in enumerate(dst)}
        for t in src:
            col = d(t, p, mode == 2)
            z = [len(col)]
            for k, v in col.items():
                z.extend([where[k], v])
            write(z)


if __name__ == "__main__":
    dump(*map(int, sys.argv[1:]))
