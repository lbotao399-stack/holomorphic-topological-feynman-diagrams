"""Planar and normal checks for the positive frame operations at order twelve."""

import sys
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add, linear, rows_for, words
from resonances import split_table, support, terms


def rows(T, f, cap):
    plane = {
        -2: [2, 5],
        0: [0, 3, 4, 7],
        8: [7, 10],
        14: [9, 12],
        22: [9, 12],
        28: [11, 14],
        30: [12, 15],
        32: range(9, 30),
        34: range(9, 30),
        36: range(9, 30),
        38: range(7, 30),
    }
    result = []
    for R in range(cap + 1):
        w = 2 * (T - R)
        for n in plane.get(w, []):
            count = 5 - f + 2 * R - n
            if count >= 0:
                result.append((R, n, w, count))
    return result


def degrees():
    generators = {sum(c) for u in range(1, 5) for c in combinations((3, 5, 7, 9), u)}
    assert not {3, 5, 7, 9}.intersection(x + y for x in generators for y in generators)
    for f, start in [(3, 7), (5, 7), (7, 9), (9, 11)]:
        for t in range(start, 20, 2):
            d = t + 11 - f
            assert d - 5 >= 8
            puncture = {
                7: [2, 9, 11, 18],
                9: [],
                11: [-2, 5, 7, 14],
                13: [],
                15: [-3, 4, 6, 13],
            }
            if t in puncture:
                assert d not in puncture[t]
            else:
                assert d > 18
    print("f, T, input rows (R,n,w,e)")
    expect = {
        (3, 11): [(4, 9, 14, 1)],
        (3, 15): [(4, 9, 22, 1)],
        (3, 19): [(5, 11, 28, 1)],
        (5, 9): [(5, 7, 8, 3), (5, 10, 8, 0)],
        (7, 13): [(6, 9, 14, 1)],
        (7, 17): [(6, 9, 22, 1)],
        (14, 13): [(9, 7, 8, 2)],
        (14, 17): [(10, 9, 14, 2)],
    }
    for f, start, cap in [(3, 11, 5), (5, 7, 5), (7, 13, 7), (14, 13, 10)]:
        for t in range(start, 20, 2):
            actual = rows(t, f, cap)
            if actual:
                print(f, t, actual)
            assert actual == expect.pop((f, t), [])
    assert not expect
    before = rows(11, 9, 12)
    print("9 11", before)
    assert {r for r, n, w, e in before} == {7, 11, 12}
    assert min(e for r, n, w, e in before if r >= 11) == 11
    for a in (2, 3, 4):
        weights = [
            j - 2 for j in range(3, 26) for i in range(j + 1) if (2 * i - j) % a == 0
        ]
        for r, n, w, e in before:
            if r >= 11:
                h = max(0, e - (3 if a == 2 else 1))
                assert sum(weights[: h + 1]) > 2 * r
    assert not rows(11, 15, 9)
    print("No degree-five ambiguity through index nine")


def low(n, bound):
    r = 6
    modes, weights, _, balanced = support(n, r)
    blocks = split_table(modes)
    previous = Counter()
    for h in (1, 2):
        ranks = Counter()
        sizes = Counter()
        pivots = defaultdict(dict)
        if n == 2:
            source = words(modes, weights, r, h)
        else:
            source = ((sum(o), o, [i for i, k in enumerate(o) if k]) for o in balanced)
        for g, o, idx in source:
            if len(idx) < h or g > bound:
                continue
            m = sum(o)
            sizes[g] += comb(len(idx) - 1, h - 1)
            if g > m:
                sizes[g - 1] -= comb(len(idx) - 1, h - 1)
            if g == bound:
                continue
            for col, (e, b) in zip(
                terms(o, idx, h, weights, blocks),
                linear(o, idx, h, weights, modes, -1 if n == 2 else 0),
                strict=True,
            ):
                if n == 2:
                    add(pivots[g], rows_for(e, b, col), 1009)
                else:
                    add(pivots[g], col, 1009)
        for g in range(h, bound):
            if n == 2:
                full = sum(k[0] for k in pivots[g])
                expected = sum(
                    comb(len(idx) - 1, h - 1)
                    for j, o, idx in words(modes, weights, r, h)
                    if j == g + 1 and j > sum(o)
                )
                assert full == expected
                ranks[g] = len(pivots[g]) - full
            else:
                ranks[g] = len(pivots[g])
            print(n, r, h, g, sizes[g], previous[g - 1], ranks[g])
            assert sizes[g] == previous[g - 1] + ranks[g]
        previous = ranks


def derivations(n, W):
    modes = [(1, 1)] + [
        (i, w + 2 - i)
        for w in range(1, W + 1)
        for i in range(w + 3)
        if (2 * i - w - 2) % n == 0
    ]
    idx = {k: i for i, k in enumerate(modes)}
    w = [i + j - 2 for i, j in modes]
    q = [(i - j) // n for i, j in modes]
    gen = list(range(2 * len(modes)))
    allowed = [k for k in gen if w[k // 2] <= W - 2]
    # Twice the mode number is the even coordinate. The next integer is odd.
    # The two coordinates of (1,1) are the spectral parameter and linear ghost.
    dp = defaultdict(Counter)
    for i, (a, b) in enumerate(modes):
        for j, (c, d) in enumerate(modes[:i]):
            k = idx.get((a + c - 1, b + d - 1))
            if k is None or a * d == b * c:
                continue
            f = a * d - b * c
            dp[2 * k + 1][2 * j + 1, 2 * i + 1] += f
            dp[2 * k][2 * j, 2 * i + 1] -= f
            dp[2 * k][2 * j + 1, 2 * i] += f

    def deriv(word, op, parity):
        sign = 1
        for i, u in enumerate(word):
            for out, coeff in op.get(u, {}).items():
                z = word[:i] + out + word[i + 1 :]
                odd = [t for t in z if t & 1]
                if len(odd) != len(set(odd)):
                    continue
                yield (
                    tuple(sorted(z)),
                    sign
                    * coeff
                    * (-1)
                    ** sum(a > b for k, a in enumerate(odd) for b in odd[k + 1 :]),
                )
            if parity and u & 1:
                sign *= -1

    if n == 3:
        # The only possible zeroth-order term is the odd coefficient of (PQ)^2.
        assert any(dp[2 * idx[2, 2] + 1].values())
    for k in gen:
        dd = Counter()
        for word, t in dp[k].items():
            for r, c in deriv(word, dp, 1):
                dd[r] += c * t
        assert not any(dd.values())

    # Supercommutator with the classical differential on every source letter.
    def delta(u, out, p):
        col = Counter()
        for word, t in deriv(out, dp, 1):
            col[u, word] += t
        for v in allowed:
            for word, c in dp[v].items():
                if u in word:
                    for y, t in deriv(word, {u: {out: 1}}, p):
                        col[v, y] += (-1 if p == 0 else 1) * c * t
        return {k: t for k, t in col.items() if t}

    def ops(length, p):
        by = defaultdict(list)
        for out in combinations_with_replacement(gen, length):
            if length == 2 and out[0] == out[1] and out[0] & 1:
                continue
            by[
                sum(w[t // 2] for t in out),
                sum(q[t // 2] for t in out),
                sum(t & 1 for t in out),
            ].append(out)
        for u in allowed:
            for out in by[w[u // 2] + 2, q[u // 2], p + (u & 1)]:
                yield (u, out)

    for length in (1, 2) if n == 3 else (1,):
        src = list(ops(length, 1))
        piv = {}
        for u, o in src:
            add(piv, Counter(delta(u, o, 1)), 1009)
        lo = {}
        if length == 2:
            for u, o in ops(1, 0):
                x = delta(u, o, 0)
                assert set(x).issubset(src)
                add(lo, Counter(x), 1009)
        assert len(src) == len(piv) + len(lo)
        assert (len(src), len(piv), len(lo)) == {
            (3, 1): (39, 39, 0),
            (3, 2): (938, 860, 78),
            (4, 1): (31, 31, 0),
        }[n, length]
        print(
            "n W",
            n,
            W,
            "gen",
            len(gen),
            "length",
            length,
            "operators",
            len(src),
            "rank",
            len(piv),
            "inner",
            len(lo),
            "gap",
            len(src) - len(piv) - len(lo),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    degrees()
    print("N R exterior degree J dimension incoming outgoing")
    for n, g in ((2, 6), (3, 4), (4, 3)):
        low(n, g)
    for n in (3, 4):
        derivations(n, 14)
