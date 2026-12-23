"""Generic restrictions through order fourteen: vertical ranks and spectral degrees."""

import sys
from collections import Counter, defaultdict
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vertical import bd, words


def rank(d, s, r, p=1009):
    def low(w):
        return s == 0 or w[-1][1] == 0

    assert s in [0, 1]
    y0 = [k for k in words(d - 1, s, r) if low(k) and k[0] == (0, 0)]
    y1 = [k for k in words(d - 1, s, r) if low(k) and k[0] != (0, 0)]
    target = {k: i for i, k in enumerate(y0 + y1)}
    source = [k for k in words(d, s, r) if (not s or k[-1][1] <= 1) and k[0] == (0, 0)]
    if s:
        source.sort(key=lambda w: -w[-1][1])
    pivots = {}
    for w in source:
        row = Counter()
        for x, n in bd(w, d):
            if x in target:
                row[target[x]] += n
        while row:
            c = max(row)
            f = row.pop(c) % p
            if not f:
                continue
            if c not in pivots:
                inv = pow(f, -1, p)
                pivots[c] = {k: v * inv % p for k, v in row.items() if v % p}
                break
            for k, v in pivots[c].items():
                u = (row[k] - v * f) % p
                if u:
                    row[k] = u
                elif k in row:
                    del row[k]
    assert all(i in pivots for i in range(len(y0), len(target)))
    a = sum(w[0] == (0, 0) for w in words(d, s, r))
    b = sum(w[0] != (0, 0) for w in words(d - 1, s, r))
    assert len(source) - len(y1) == a - b
    return a - b, len(pivots) - len(y1)


def degrees(t, verbose):
    needed = defaultdict(set)
    for h in range(1, t // 2 + 1):
        for r in range(1, t // 2 + 1):
            for m in range(h + 1, r + 1 - comb(h + 1, 2)):
                v = 2 * m - 3 if h == 1 else 0
                v += (r - m - v) % 2
                zeros = 3 * v + 6
                if h == 1 and r > 2 * m - 1:
                    zeros += 6
                e = t - 2 * r - 2 * h + m - zeros
                options = [s for s in range(e // 3 + 1) if e - 3 * s != 1]
                if options:
                    if verbose:
                        print(t, h, r, m, v, zeros, e, options)
                    needed[h, r].update(options)
    return needed


def main():
    needs = defaultdict(set)
    print("T h R m repeated_order required_degree remaining_degree allowed_s")
    for t in range(11, 26, 2):
        for case, vals in degrees(t, t >= 21).items():
            needs[case].update(vals)
    print("Combined rank requirements h R s")
    for (h, r), vals in sorted(needs.items()):
        print(h, r, sorted(vals))
    assert needs.pop((1, 3)) == {0, 1, 2}
    print("R=3 h=1 s=0,1,2 covered by vertical.py")
    print("h R s integrated_dimension incoming_rank outgoing_rank")
    for (h, r), vals in sorted(needs.items()):
        for s in sorted(vals):
            dim, b = rank(h + 2, s, r)
            _, e = rank(h + 3, s, r)
            print(h, r, s, dim, b, e)
            assert dim == b + e
        words.cache_clear()
    print("No positive exterior generic input through T=25")
    for t in [21, 23, 25]:
        print("Scalar T, R, weight, degree ceiling", t, 1, 2 * (t - 1), 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
