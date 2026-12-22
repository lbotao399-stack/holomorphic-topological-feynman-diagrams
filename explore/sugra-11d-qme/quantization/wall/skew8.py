"""Exterior weight and Pieri checks in the eight-slot cubic comparison."""

from collections import Counter, defaultdict
from itertools import combinations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from planes import bott, cubic_weights, exterior


def basis(r):
    cub = list(cubic_weights(r))
    order = {x: i for i, x in enumerate(cub)}

    def sort(t):
        u = t[0]
        ys = t[1:]
        if len(set(ys)) < 3:
            return (), 0
        return (u,) + tuple(sorted(ys, key=order.get)), (-1) ** sum(
            order[i] > order[j] for i, j in combinations(ys, 2)
        )

    b = defaultdict(list)
    for i in range(r):
        for t in combinations(cub, 3):
            wt = tuple(sum(x[j] for x in t) + (i == j) for j in range(r))
            b[wt].append((tuple(int(i == j) for j in range(r)),) + t)
    return b, sort


def wedgetest():
    b, sort = basis(3)
    for w in ((6, 4, 0), (6, 3, 1), (7, 3, 0), (7, 2, 1)):
        piv = {}

        def take(v, piv=piv):
            v = Counter(v)
            while v:
                j = min(v)
                n = v[j] % 1009
                if not n:
                    del v[j]
                    continue
                if j not in piv:
                    piv[j] = {i: a * pow(n, -1, 1009) % 1009 for i, a in v.items()}
                    return True
                for i, a in piv[j].items():
                    v[i] -= n * a
            return False

        for j in (1, 2):
            t = list(w)
            t[j] -= 1
            t[j - 1] += 1
            for unit in b[tuple(t)]:
                v = Counter()
                for i, m in enumerate(unit):
                    if m[j - 1]:
                        u = list(m)
                        u[j - 1] -= 1
                        u[j] += 1
                        target, sgn = sort(unit[:i] + (tuple(u),) + unit[i + 1 :])
                        if sgn:
                            v[target] += sgn * m[j - 1]
                take(v)
        v = (w[0] - 6, w[1] - 1, w[2])
        target, sgn = sort(((1, 0, 0), (3, 0, 0), (2, 1, 0), v))
        deficit = sum(
            exterior(3)[3][w[:i] + (w[i] - 1,) + w[i + 1 :]]
            for i in range(3)
            if w[i] > (w[i + 1] if i < 2 else 0)
        )
        assert len(piv) == len(b[w]) - deficit
        old = len(piv)
        assert take({target: sgn})
        print(w, "weight space", len(b[w]), "lowerings", old, "augmented", len(piv))


def skew_bott():
    first = []
    second = []
    for j, coefs in enumerate(exterior(4)):
        for w, m in coefs.items():
            for i in range(4):
                if i and w[i - 1] == w[i]:
                    continue
                a = list(w)
                a[i] += 1
                lam = tuple(6 - x for x in a[::-1])
                deg, _ = bott(8, lam)
                if j == 1:
                    first.extend([lam] * m)
                if j == 2:
                    second.extend([lam] * m)
                if j >= 2:
                    assert deg != j - 1
                if j >= 3:
                    assert deg != j - 2
    print("cubic one", sorted(first))
    print("cubic two", sorted(second))
    print("higher terms into degrees zero and one", 0)
    for j, coefs in enumerate(exterior(3)):
        for w in coefs:
            lam = tuple(5 - x for x in w[::-1])
            deg, _ = bott(7, lam)
            if j >= 2:
                assert deg != j - 1
    print("seven slots (5,5,5) higher terms", 0)


if __name__ == "__main__":
    skew_bott()
    wedgetest()
