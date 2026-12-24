"""The last Clifford filtration at determinant ten."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import sys

base = (
    (Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent).resolve().parent
)
del sys.argv[1:]
sys.path.insert(0, str(base / "twelve"))
import prepare  # noqa: E402
import transport as tr  # noqa: E402

assert base == prepare.paths
prior = run_path(str(base / "spin-ten" / "first.py"))
words = [
    (k, (i == 1) + (j == 1), (i == 2) + (j == 2))
    for k, i, j in prior["words"]
    if (k, i, j) != (2, 1, 2)
]
pieri = prior["pieri"]
kostant = prior["kostant"]
tr.dual = lambda x: tuple(10 - y for y in reversed(x))
H = tr.rows()
H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})


@cache
def lists(cost, start=0):
    if cost == 0:
        return {((), 0, 0)}
    return {
        ((k,) + ks, x + u, y + v)
        for t, (k, u, v) in enumerate(words[start:], start)
        if k - u <= cost
        for ks, x, y in lists(cost - k + u, t)
    }


def middle(h, s, r):
    terms = set()
    for j in range(6):
        e0 = 13 - h - 2 * s - 4 * r - j
        for cost in range(2, e0 - 1):
            for ks, x, y in lists(cost):
                L = x - len(ks) - 2
                if L < 0:
                    continue
                e = sum(ks) - len(ks)
                assert e - L == cost + 2
                d = e0 - e
                holes = d + L + 2 + y - j
                if not 0 <= holes <= 10:
                    continue
                if holes == 10:
                    assert L <= 1
                    continue
                for a, beta in kostant(10 + h, holes, d, L):
                    if 2 * L - beta + y - x > 0:
                        continue
                    terms.update(pieri(a, ks))
    return terms


def edges(h, s, r):
    terms = set()
    # (tail length t, x plus long words, path excess, c power)
    # Chain edge i=0; cochain edge j=0.
    for t, head, excess, strip in [(1, 9, 13, 2), (3, 10, 12, 3)]:
        assert head == (17 + t) // 2
        for b in range(7):
            for c in range(4):
                a = head - b - c
                if a < 0 or a > 5 or 2 * b + 4 * c + 2 * s + 4 * r + h != excess:
                    continue
                for w in pieri((0,) * 5, (a,) + (3,) * b + (5,) * c):
                    for v in product(
                        range(w[0], w[0] + strip + 1),
                        *(range(y, x + 1) for x, y in zip(w, w[1:])),
                    ):
                        if sum(v) - sum(w) == strip:
                            terms.add(v)

    return terms


def free(h, s, r):
    terms = set()
    for x in range(6):
        for b in range(8):
            for c in range(5):
                m = x + b + c
                if m < 9 or x + 3 * b + 5 * c + 2 * s + 4 * r + h != 23:
                    continue
                for order in range(m - 7 + 1):
                    if (m - order) % 2 == 0:
                        continue
                    for w in pieri((0,) * 5, (x,) + (3,) * b + (5,) * c):
                        for v in product(
                            range(w[0], w[0] + order + 1),
                            *(range(y, x + 1) for x, y in zip(w, w[1:])),
                        ):
                            if sum(v) - sum(w) == order:
                                terms.add(v)
    return terms


def scan():
    survivors = {}
    counts = Counter()
    high = Counter()
    for h in range(8):
        for s in range(5):
            for r in range(3):
                if h + 2 * s + 4 * r > 9:
                    continue
                cy = (2,) * s + (4,) * r
                W = {v for v in middle(h, s, r) if min(v) >= 0 and max(v) <= 10 + h}
                A = {v for v in edges(h, s, r) if min(v) >= 0 and max(v) <= 10 + h}
                F = free(h, s, r)
                wt = tr.targets(H, h, cy) & (W | A | F)
                for j, Z in enumerate([W, A, F, wt]):
                    counts[h, j] += len(Z)
                if wt:
                    assert h == 1 and s in {3, 4} and r == 0
                    assert not wt & (A | F)
                    assert all(
                        (v[0] in {10, 11} and v[1] == 5) if s == 3 else v[0] == 4
                        for v in wt
                    )
                    survivors[h, s] = len(wt)
                if h >= 6:
                    for w in W | A | F:
                        for v in tr.append(w, cy, h):
                            x = tr.dual(v)
                            pos = sum(max(0, n) for n in x)
                            if sum(x) < h or pos - sum(x) > h:
                                continue
                            a, b, c, d, e = x
                            high[h] += 1
                            assert a <= 10
                            if h == 6:
                                assert d >= 3 or e >= 2 or b >= 5 and pos >= 13
                            else:
                                assert e >= 3 or c >= 5
                tr.previous.cache_clear()
                tr.horizontalstrip.cache_clear()
                tr.vert.cache_clear()
                pieri.cache_clear()
    print("h middle edges free passive-survivors")
    for h in range(8):
        print(h, *(counts[h, j] for j in range(4)))
    assert survivors == {(1, 3): 24, (1, 4): 5}
    print("survivors by h and two-form count", sorted(survivors.items()))
    print("strict high weights with support multiplicity", sorted(high.items()))


def plane_check():
    # Each support represents an exterior basis element in eighteen dimensions.
    # The infinitesimal rotation interchanges the two occupied states 01 and 10.
    # The subsequent double contraction requires both bits to be 1.
    trials = 0
    for basis in combinations(range(18), 16):
        for i, j in combinations(range(18), 2):
            if (i in basis) == (j in basis):
                continue
            rotated = set(basis) ^ {i, j}
            assert not {i, j} <= rotated
            trials += 1
    point = run_path(str(base / "pure-nine" / "pure.py"))["point"]
    assert all(sum(w) == 14 for w in point(14))
    assert all(w[0] <= 5 for w in point(16))
    print(
        "odd degree-16 open generator types",
        len(point(16)),
        "nonzero rotations",
        trials,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    scan()
    plane_check()
