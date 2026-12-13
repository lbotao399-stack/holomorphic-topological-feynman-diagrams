"""Weyl multiplicities and sparse polarized rank checks for the negative twists."""

import json
import subprocess
import sys
from collections import Counter
from functools import cache
from itertools import permutations


def compositions(d, n):
    if n == 1:
        yield (d,)
    else:
        for i in range(d + 1):
            for w in compositions(d - i, n - 1):
                yield (i,) + w


def partitions(d, lo=2):
    if not d:
        yield ()
    for t in range(lo, d + 1):
        for v in partitions(d - t, t):
            yield (t,) + v


@cache
def adams(t, j):
    # Even t=2r means closed r-jet. Odd t=2r-1 means solenoidal r-jet.
    odd = t % 2
    jet_order = t // 2 + odd
    c = Counter()
    for w in compositions(jet_order + 1 - odd, 5):
        for a in range(5):
            c[tuple(j * (v + (1 - 2 * odd) * (i == a)) for i, v in enumerate(w))] += 1
    for w in compositions(jet_order + 2 - 3 * odd, 5):
        c[tuple(j * v for v in w)] -= 1
    return [(e, m * (-1) ** ((j - 1) * odd)) for e, m in c.items() if m]


@cache
def coefficient(parts, weight):
    if not parts:
        return int(not any(weight))
    if sum(min(0, a) for a in weight) < -sum(t % 2 for t in parts):
        return 0
    # Start with a power of minimal multiplicity, taking highest t on ties.
    t = min(set(parts), key=lambda u: (parts.count(u), -u))
    n = parts.count(t)
    rest = list(parts)
    ans = 0
    for j in range(1, n + 1):
        rest.remove(t)
        for (a, b, c, d, e), z in adams(t, j):
            w = (weight[0]-a, weight[1]-b, weight[2]-c, weight[3]-d, weight[4]-e)
            ans += z * coefficient(tuple(rest), tuple(sorted(w, reverse=True)))
    assert not ans % n and ans >= 0
    return ans // n


def dimension(parts, b):
    # Total GL5 size determines the determinant shift.
    size = sum((t // 2 if t % 2 else t // 2 + 2) for t in parts)
    assert (size - 2 * b) % 5 == 0
    k = (size - 2 * b) // 5
    trace = Counter()
    for p in permutations(range(5)):
        sign = (-1) ** sum(a > v for i, a in enumerate(p) for v in p[i+1:])
        trace[tuple(sorted((k + (i < 2) * b + p[i] - i for i in range(5)), reverse=True))] += sign
    return sum(z * coefficient(parts, w) for w, z in trace.items() if z)


def profiles():
    for q in range(5, -16, -1):
        for v in partitions(q + 15):
            b = len(v) - q - 5
            if b < 0:
                continue
            n = dimension(v, b)
            if n:
                assert v[-1] <= 7
                yield (q, b, n, *(v.count(i) for i in range(2, 8)))


def main():
    rows = sorted(profiles(), key=lambda r: (-r[0], -r[1], sum(r[4::2]), r[3], r[4]))
    data = ''.join(' '.join(map(str, row)) + '\n' for row in rows)
    if len(sys.argv) == 1:
        print(data, end='')
        return
    ranks = subprocess.check_output([sys.argv[1]], input=data, text=True)
    receipt(rows, ranks)


def receipt(rows, ranks):
    ranks = dict(tuple(map(int, r.split())) for r in ranks.splitlines())
    assert sorted(ranks) == list(range(-7, 6))
    answer = []
    for q in range(-15, 6):
        n = sum(r[2] for r in rows if r[0] == q)
        incoming, outgoing = ranks.get(q, 0), ranks.get(q+1, 0)
        assert incoming + outgoing == n
        answer.append(dict(q=q, dimension=n, incoming=incoming, outgoing=outgoing))
    print(json.dumps(dict(
        prime=104729,
        degrees=answer,
        columns=['q', 'b', 'dimension', 'F1', 'X2', 'F2', 'X3', 'F3', 'X4'],
        profiles=rows,
    ), indent=2))


if __name__ == '__main__':
    main()
