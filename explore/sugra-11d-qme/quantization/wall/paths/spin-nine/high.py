"""Order-nine Clifford kernel at f=7. Reuse the first-family Pieri tests."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("first.py")))
counts = source["counts"]
reflected = source["reflected"]
pieri = source["pieri"]
room = source["room"]
higher = source["higher"]


def profiles(h):
    N = 9 + h
    choices = {
        (s, r, tuple(k for k, _, _ in W if k >= 3))
        for s, r, W, _, _ in reflected(7, h, 0)
    }
    print("long profiles", h, len(choices))
    for s, r, Y in sorted(choices):
        assert 2 <= sum(k % 2 for k in Y) <= 3
        q = 11 - h - 2 * s - 4 * r - sum(k - 1 for k in Y)
        for j in range(q + 1):
            for Z in higher(Y):
                for n in range(q + 1 - j):
                    for U in combinations_with_replacement(
                        ((2, 0, 0), (2, 0, 1), (2, 0, 2)), n
                    ):
                        d = q - j - n
                        W = U + Z
                        _, i1, i2 = counts(W)
                        for v in range(i1 - len(W) - 1):
                            a = 7 + v + len(W) - i1
                            b = 3 + j - v - i2 - d
                            if not 0 <= a <= 5 or not 0 <= b <= 5:
                                continue
                            for low, mid, top in combinations_with_replacement(
                                range(N + 2), 3
                            ):
                                L = (top, top, mid, mid, low, low)
                                u = L[b]
                                if top + mid + low - u != d:
                                    continue
                                alpha = tuple(
                                    x + 1 - (i > b) for i, x in enumerate(L) if i != b
                                )
                                cols = tuple(
                                    sorted(
                                        [k for k, _, _ in W]
                                        + [a]
                                        + [2] * s
                                        + [4] * (r + h)
                                    )
                                )
                                strips = h + s + r
                                if any(
                                    room(beta, N, v, strips)
                                    for beta in pieri(alpha, cols)
                                ):
                                    yield s, r, j, W, d, a, b, u, v, alpha


def main():
    results = Counter()
    for h in range(12):
        shapes = set()
        for s, r, j, W, d, a, b, u, v, alpha in profiles(h):
            assert r == 0
            sym = 0
            if h == 5 and s == 0 and d == 2:
                assert W == ((3, 1, 1),) * 2 and j == v == 0 and a == 5
                assert b == 1
                assert alpha[0] == u + 1 and alpha[1:] in {(2, 2, 0, 0), (1, 1, 1, 1)}
                # Strip off a symmetric factor of length u+1.
                alpha = alpha[1:] + (0,)
                sym = 1
            if h == 7 or (h == 5 and s == 1):
                assert d == 0 and W == ((3, 1, 1),) * 2 and a == 5 and b == 3
                assert j == u == v == 0
            results[h, s, sym] += 1
            for y in pieri(alpha, (a,) + tuple(k for k, _, _ in W) + (1,) * v):
                shapes.add((s, sym, y))
        for s, sym in sorted({(s, b) for s, b, _ in shapes}):
            group = sorted(x for ss, b, x in shapes if ss == s and b == sym)
            maxima = tuple(max(x[i] for x in group) for i in range(5))
            last = min(x[4] for x in group)
            print(
                "transport",
                h,
                s,
                sym,
                "profiles",
                results[h, s, sym],
                "types",
                len(group),
                "maxima",
                maxima,
                "last",
                last,
            )
            if sym:
                assert h == 5 and s == 0 and maxima[0] <= 5
            elif h + s <= 5:
                assert maxima[5 - h - s] + 2 + s < 9
            elif h == 6:
                assert s == 0 and maxima[0] <= 5 and last >= 1
            else:
                assert (h, s) in ((5, 1), (7, 0)) and maxima[0] <= 4
    assert results == {
        (3, 1, 0): 14,
        (3, 2, 0): 1,
        (4, 0, 0): 55,
        (4, 1, 0): 4,
        (5, 0, 0): 14,
        (5, 0, 1): 23,
        (5, 1, 0): 1,
        (6, 0, 0): 4,
        (7, 0, 0): 1,
    }


if __name__ == "__main__":
    assert __debug__
    main()
