"""Shapes of the polarization resolution at two current slots."""

from collections import Counter
from itertools import combinations


def sym(n):
    return Counter({(n - i, n - i, i, i, 0): 1 for i in range(n // 2 + 1)})


def wedge(t, k=2):
    out = Counter()
    for p, f in t.items():
        for I in combinations(range(5), k):
            w = tuple(p[j] + (j in I) for j in range(5))
            if tuple(sorted(w, reverse=True)) == w:
                out[w] += f
    return out


def shapes(s):
    if s == 2:
        return wedge(sym(4))
    if s == 1:
        return wedge(wedge(sym(4)) - sym(5))
    return wedge(
        (wedge(wedge(sym(4), 3), 1) - wedge(sym(4), 4)) + sym(6) - wedge(sym(5))
    )


assert __debug__
for s in [0, 1, 2]:
    m = 7 - s
    for w in shapes(s):
        assert sum(w) == 2 * m and w[0] <= m and w[0] + w[1] <= 12 - s
    for r in [0, 1, 2]:
        out = []
        for w in shapes(s):
            if sum(w) != 2 * m or w[0] + w[1] != 10 - s + r:
                continue
            n = 9 - w[0]
            g = w[1] - w[2]
            t = w[0] - w[1]
            if g < r + 2:
                assert (r, g, t) in [(0, 1, 2), (1, 2, 1), (1, 2, 2), (1, 2, 3)]
            out.append(("".join(map(str, w)), g, t))
        print(s, r, sorted(out, key=lambda x: x[1]))
