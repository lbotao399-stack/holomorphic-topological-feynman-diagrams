"""Tenth wall projections and the simultaneous seventh-order change."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def cuts():
    for h, s, r in product(range(6, 23), range(12), range(1, 6)):
        if h + 2 * s + 4 * r != 22:
            continue
        if r == 1 and s + r + 1 >= 5:
            yield h, s, r, "same", s + r + 1
        if r <= 2 and s + r - 1 >= 5:
            yield h, s, r, "different", s + r - 1


def marks():
    for h, b, c, s in product(range(5, 23), range(11), range(2), range(11)):
        if (b + c) % 2 and h + 2 + 3 * b + 5 * c + 2 * s == 22:
            if h == 5 and b + c > 1:
                continue
            yield h, b, c, s


def matrix_cost(paths, cycles):
    # A closed cycle with j paths requires j separate new matrices.
    # A singleton cycle of a single path and one matrix has higher
    # cyclic Lie degree. A cycle of new matrices only has length >= 2.
    return min(
        sum(max(2, j) for j in distribution)
        for distribution in product(range(paths + 1), repeat=cycles)
        if sum(distribution) == paths
    )


def power_range(m, n):
    return (m <= 12 and n <= 11) or (m <= 16 and n <= 10)


def bracket(first, second, limit):
    out = defaultdict(Fraction)
    for (u, x), (v, y) in product(first, second):
        w = u + v - 1
        if 1 <= w <= limit:
            out[w, *sorted((x, y))] += first[u, x] * second[v, y]
    return out


def change():
    # The letter D denotes the actual term d_2 Z_2 of count four.
    A = {(w, f"A{w}"): 1 for w in range(0, 11, 2)}
    QZ = {(0, "A0"): 1, (2, "A2"): 1, (4, "D"): 1}
    Z = {(0, "Z0"): 1, (2, "Z2"): 1}
    mid = {k: A.get(k, 0) - Fraction(QZ.get(k, 0), 2) for k in A.keys() | QZ.keys()}
    end = {k: A.get(k, 0) - QZ.get(k, 0) for k in mid}
    flow = bracket(mid, Z, 7)
    direct = bracket(end, end, 7)
    old = bracket(A, A, 7)
    correction = bracket(mid, QZ, 7)
    for key in direct.keys() | old.keys() | correction.keys():
        assert direct[key] == old[key] - 2 * correction[key]
    assert {key: val for key, val in direct.items() if val} == {
        (7, "A4", "A4"): 1,
        (7, "A4", "D"): -2,
        (7, "D", "D"): 1,
    }
    assert flow[5, "A6", "Z0"] == flow[7, "A8", "Z0"] == flow[7, "A6", "Z2"] == 1
    for count in [1, 3, 5, 7]:
        terms = [
            (x, y, str(a)) for (w, x, y), a in sorted(flow.items()) if w == count and a
        ]
        print("change", count, terms)
    print("surviving square", sorted((k, v) for k, v in direct.items() if v))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    options = list(cuts())
    print("cuts (vectors, metric currents, fourth traces, type, maximum cycles)")
    for item in options:
        print(*item)
    assert min(s for h, s, r, kind, total in options if kind == "different") == 4
    assert all(total < 7 or kind == "same" for h, s, r, kind, total in options)
    multiple = [x for x in marks() if x[1] + x[2] >= 3]
    assert multiple == [
        (7, 2, 1, 1),
        (7, 3, 0, 2),
        (9, 2, 1, 0),
        (9, 3, 0, 1),
        (11, 3, 0, 0),
    ]
    print("multiple paths (vectors, triples, quintuples, old cycles)", multiple)
    for h, b, c, s in multiple:
        assert matrix_cost(b + c, 5 - s) > 5
    print("minimum new matrices for three paths and three cycles", matrix_cost(3, 3))
    assert {(h, s) for h, b, c, s in marks() if b + c == 1 and b == 1} == {
        (h - 1, s) for h in range(6, 19, 2) for s in range(7) if h + 2 * s + 4 == 22
    }
    for h, b, c, s in marks():
        if b + c == 1 and s + 3 >= 7:
            print("one path for seven or more cycles", h, b, c, s)
    for m, n in product(range(18), range(13)):
        if power_range(m, n):
            assert all(power_range(a, b) for a in range(m + 1) for b in range(n + 1))
    for w in [8, 7, 6, 5]:
        h = 25 - 2 * w
        m = 21 - w
        assert h + w == m + 4 and 2 * 10 == m + w - 1 and power_range(m, 10)
        assert not power_range(m, 11)
        print("determinant 10 (power, vectors, forms)", m, h, w)
    assert all(w >= 7 for w in range(1, 19, 2) if (14 + w - 1) // 2 >= 10)
    assert {
        (i, j, loops)
        for i, j, loops in product(range(7, 15, 2), range(7, 15, 2), range(0, 5, 2))
        if i + j + 3 * loops <= 14
    } == {(7, 7, 0)}
    print("self-pair coefficient times pi^20", -1 / (2 * Fraction(-1, 6) * 2**32))
    change()
