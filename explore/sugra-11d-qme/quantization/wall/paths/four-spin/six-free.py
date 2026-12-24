"""Strip bounds for the simultaneous lift and its outgoing comparison."""

from collections import Counter
from itertools import combinations, product

assert __debug__


def shapes(q):
    for w in combinations(range(q + 5), 5):
        v = tuple(reversed([x - i for i, x in enumerate(w)]))
        if sum(v) == q and v[0] <= q // 2:
            yield v


def potentials(v, s, r):
    if s + r == 0:
        yield v
        return
    for slots in combinations(range(5), 3 if r else 1):
        w = tuple(x + (i in slots) for i, x in enumerate(v))
        if w == tuple(sorted(w, reverse=True)):
            yield from potentials(w, s - int(r == 0), max(0, r - 1))


def sectors(q):
    for s, r in product(range(q // 2 + 1), range(q // 4 + 1)):
        n = q - 2 * s - 4 * r
        if n >= 0:
            yield n, s, r


def upper(w, n, k):
    return 99 if n >= k else w[k - 1 - n]


def excluded(w, n, h):
    if h == 6:
        return upper(w, n, 3) <= 6 and upper(w, n, 4) <= 4
    assert h == 7
    return upper(w, n, 3) <= 4


def sections(v, q):
    if q < 9:
        return False
    if q == 9:
        return v[0] <= 3
    if q == 10:
        return v[0] + v[1] <= 8
    return True


def run():
    counts = Counter()
    for h in (6, 7):
        for q, s, r in sectors(12):
            for v in shapes(q):
                for w in potentials(v, s, r):
                    if excluded(w, s + r, h):
                        continue
                    assert q <= 8 or (h == 7 and q == 10 and v[0] >= 5)
                    if h == 6 and q > 6:
                        assert q == 8 and v == (4, 4, 0, 0, 0)
                    counts[h, q] += 1
    print("lattice types by test degree and raw count", sorted(counts.items()))
    for h in (6, 7):
        for q, s, r in sectors(19 - h):
            for v in shapes(q):
                if not sections(v, q):
                    continue
                for w in potentials(v, s, r):
                    assert excluded(w, s + r, h)
    print("positive non-torsion section tests exhausted")
    choices = set()
    for q, s, r in sectors(13):
        for a, b in product(range(5), range(3)):
            if a + b < 2 or (a + b) % 2 or 3 * a + 5 * b + 1 != q:
                continue
            for v in shapes(q - 1):
                if v[0] > a + b:
                    continue
                for w in potentials(v, s, r):
                    if not excluded(w, s + r + 1, 6):
                        choices.add((a, b, s, r))
    assert all(a + b == 2 and a for a, b, s, r in choices)
    print("torsion upper list (triples, quintuples, D, fourth)", sorted(choices))
    for q, s, r in sectors(11):
        if q < 9:
            continue
        for v in shapes(q):
            if q == 9 and v[0] > 3:
                continue
            for w in potentials(v, s, r):
                assert excluded(w, s + r, 7)
    for q, s, r in sectors(12):
        for v in shapes(q):
            if sections(v, q):
                for w in potentials(v, s, r):
                    assert excluded(w, s + r, 7)
    print("homogeneous seven-vector tests exhausted")
    # A triple paired to a quintuple at relative order zero.
    for s, r in [(2, 0), (0, 1)]:
        for w in potentials((2, 2, 2, 1, 1), s, r):
            assert excluded(w, s + r, 6) and excluded(w, s + r, 7)
    print("zero-order mixed product excluded on both lists")


if __name__ == "__main__":
    run()
