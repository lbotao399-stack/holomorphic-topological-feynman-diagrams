"""Exact labelled operator controls and full finite Tor inventory for level 36."""
from functools import cache
from itertools import permutations, product
import json
from math import factorial, prod

import factor_first  # sets up the original endpoint imports
from polarized import add, cycles, delta, swapped


@cache
def group(n, slots, scale, signed):
    rows = []
    for images in permutations(slots):
        p = list(range(n))
        for i, j in zip(slots, images):
            p[i] = j
        c = len(cycles(p)) - (n-len(slots))
        rows.append((tuple(p), (-1)**((len(slots)-c)*signed)*scale**c))
    return tuple(rows)


def check_actions():
    counts = []
    for n in range(1, 6):
        for k in (1, 3, 4, 9):
            cases = terms = 0
            for tags in product('xyh', repeat=n):
                m = ''.join(tags)
                if 'h' not in m:
                    continue
                y = tuple(i for i, t in enumerate(tags) if t == 'y')
                active = tuple(i for i, t in enumerate(tags) if t != 'x')
                inp = {(p, m): c for p, c in group(n, y, 2, False)}
                actual = delta(inp, k, 2)
                expected = {}
                for i, t in enumerate(tags):
                    if t != 'h':
                        continue
                    s = (-1)**m[:i].count('h')
                    mx = m[:i] + 'x' + m[i+1:]
                    my = m[:i] + 'y' + m[i+1:]
                    for p, c in group(n, tuple(sorted(y + (i,))), 2, False):
                        add(expected, (p, my), s*c)
                    for p, c in group(n, y, 2, False):
                        add(expected, (p, mx), k*s*c)
                        for j in active:
                            if j != i:
                                add(expected, (swapped(p, i, j), mx), -s*c)
                    # G^- on the smaller active set after the x change.
                    rhs = {}
                    smaller = tuple(j for j in active if j != i)
                    for p, c in group(n, smaller, k, True):
                        add(rhs, p, k*c)
                        for j in smaller:
                            add(rhs, swapped(p, i, j), -c)
                    assert rhs == dict(group(n, active, k, True))
                assert expected == actual
                terms += len(actual)
                cases += 1
            assert cases == 3**n-2**n
            counts.append([n, k, cases, terms])
    return counts


def colour_identity():
    counts = []
    for n in range(7):
        original = dict(group(n, tuple(range(n)), 2, False))
        coloured = {}
        for colours in product((0, 1), repeat=n):
            for p in permutations(range(n)):
                if all(colours[i] == colours[p[i]] for i in range(n)):
                    add(coloured, p, 1)
        assert original == coloured
        assert sum(coloured.values()) == factorial(n+1)
        counts.append([n, len(original), sum(coloured.values())])
    return counts


def partitions(total, rows, width):
    if total == 0:
        yield ()
    elif rows:
        for first in range(min(total, width), 0, -1):
            for rest in partitions(total-first, rows-1, first):
                yield (first,) + rest


def transpose(p):
    return tuple(sum(a >= i for a in p) for i in range(1, max(p, default=0)+1))


def dimension(p):
    dual = transpose(p)
    hooks = prod(a-j + dual[j]-i-1 for i, a in enumerate(p) for j in range(a))
    return factorial(sum(p)) // hooks


def tor(h, q=18):
    # Specialize Raicu-Weyman (1.4), (1.6), Theorem 3.1 to the rank-two quotient.
    pairs = []
    for s in range(1, q-1):
        extra = h-s*s
        for a in range(extra+1):
            for alpha in partitions(a, s, q-s-2):
                for beta in partitions(extra-a, q-s-2, s):
                    def shape(u, v):
                        return tuple(s+x for x in u) + (s,)*(s+2-len(u)) + v
                    left = shape(alpha, beta)
                    right = shape(transpose(beta), transpose(alpha))
                    assert sum(left) == sum(right) == h+2*s
                    assert max(left[0], right[0]) <= h
                    pairs.append((s, left, right))
    return pairs


def inventory():
    rows = []
    for h in range(1, 11):
        pairs = tor(h)
        maximum = max(r[0] for _, _, r in pairs)
        assert maximum == h
        first_missing = sum(r[0] > 9 for _, _, r in pairs)
        assert first_missing == int(h == 10)
        rows.append(dict(antifields=h, pairs=len(pairs),
                         inverse_degrees=sorted({2*s for s, _, _ in pairs}),
                         max_width=maximum, outside_width_nine=first_missing))
    assert [sum(dimension(a)*dimension(b) for s, a, b in tor(h) if s == 1)
            for h in range(1, 5)] == [1, 6, 28, 120]
    return rows


if __name__ == '__main__':
    print(json.dumps(dict(action_counts=check_actions(), colour_counts=colour_identity(),
                          tor=inventory(), vacuum=factorial(9)*factorial(10)), indent=2))
