"""Independent spin and determinant multiplicities by direct raw mode enumeration."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations

from frame import WEIGHT, sectors


def add(x, y):
    return tuple(i + j for i, j in zip(x, y))


def jets(k, d):
    if k == 0 and d == 0:
        return
    for r in range(d + 1):
        for s in range(d - r + 1):
            for i, j in enumerate(WEIGHT[k]):
                shift = (-1, 0, 1)[k]
                yield (
                    r + shift * (i // (1 + (k == 2)) == 0),
                    s + shift * (i // (1 + (k == 2)) == 1),
                    d - r - s + shift * (i // (1 + (k == 2)) == 2),
                    j,
                )


@cache
def char(k):
    n = (5, 5, 4)[k]
    bounds = (8, 6, 6)[k]
    out = [[Counter() for d in range(bounds + 1)] for r in range(n + 1)]
    out[0][0][0, 0, 0, 0] = 1
    for d in range(bounds + 1):
        for w in jets(k, d):
            for r in range(n) if k == 2 else reversed(range(n)):
                for b in range(bounds + 1 - d):
                    y = out[r + 1][b + d]
                    for t, c in out[r][b].items():
                        y[add(t, w)] += c
    return out


@cache
def coeff(s, degree, goal):
    if not s:
        return int(not degree and not any(goal))
    if len(s) == 1:
        k, r = s[0]
        p = char(k)[r]
        return p[degree][goal] if 0 <= degree < len(p) else 0
    k, r = s[0]
    return sum(
        v * coeff(s[1:], degree - d, tuple(i - j for i, j in zip(goal, w)))
        for d, b in enumerate(char(k)[r])
        if d <= degree
        for w, v in b.items()
    )


def dim(sec):
    x, _a, o = sec
    D = x + o // 2 + 3
    t = 1 + o // 2
    species = tuple(
        sorted(((k, r) for k, r in enumerate(sec) if r), key=lambda i: i[1])
    )
    c = 0
    for w in permutations(range(3)):
        sign = (-1) ** sum(w[i] > w[j] for i, j in combinations(range(3), 2))
        for s in range(4):
            for e in combinations(range(3), s):
                q = tuple(t + w[i] - i - (i in e) for i in range(3))
                c += (
                    sign
                    * (-1) ** s
                    * (
                        coeff(species, D - s, q + (0,))
                        - coeff(species, D - s, q + (2,))
                    )
                )
    return c


if __name__ == "__main__":
    for n in [3, 4, 5]:
        c = [dim(z) for z in sectors(n)]
        assert (
            c
            == {
                3: [0, 0, 0, 0, 1, 1],
                4: [1, 0, 4, 0, 6, 6, 14, 19, 7],
                5: [0, 2, 3, 13, 0, 12, 10, 56, 90, 104, 40, 86],
            }[n]
        )
        print(n, c, sum(c), flush=True)
