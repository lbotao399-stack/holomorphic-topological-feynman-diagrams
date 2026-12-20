"""Pieri multiplication, endpoint compatibility, and the final Hamiltonian wedge."""

from collections import Counter
from fractions import Fraction
from math import comb

from check_ham import boundary


def partitions(k):
    return [(a, k - a) for a in range(4) if 0 <= k - a <= a]


def rank(C):
    rows = [[Fraction(n) for n in r] for r in C if any(r)]
    if not rows:
        return 0
    x = rows.pop()
    j = next(i for i, v in enumerate(x) if v)
    return 1 + rank([[b - a * r[j] / x[j] for a, b in zip(x, r)] for r in rows])


def pieri(k, degree):
    cols = partitions(k + degree)
    return [
        [
            int(c >= a and d >= b and (degree == 1 or (c == a + 1 and d == b + 1)))
            for c, d in cols
        ]
        for a, b in partitions(k)
    ]


def base():
    dims = [len(partitions(k)) for k in range(7)]
    ranks = [rank(pieri(k, 1)) for k in range(7)]
    h = [y for k, d in enumerate(dims) for y in (d - ranks[k - 1], d - ranks[k])]
    assert [i for i, u in enumerate(h) if u] == [0, 4, 9, 13] and sum(h) == 4
    assert rank(pieri(1, 1) + pieri(0, 2)) == 2
    assert pieri(4, 1) == [[1], [1]] and pieri(4, 2) == [[1], [0]]
    print("Grassmannian Betti numbers in even degrees", dims)
    print(
        "orbit cohomology degrees", [i for i, u in enumerate(h) if u], "each rank one"
    )
    print("second Chern class ranks, 0 to 4 and 9 to 13", 1, 1)


def chain18():
    full = tuple((a, h - a) for h in (1, 2, 3, 4) for a in range(h + 1))
    wedge = {full + ((a, 5 - a), (5 - a, a)): (-1) ** a * comb(5, a) for a in range(3)}
    image = Counter()
    raised = Counter()
    for w, c in wedge.items():
        for i, (a, b) in enumerate(w):
            u = (a + 1, b - 1)
            if b and u not in w:
                raised[w[:i] + (u,) + w[i + 1 :]] += b * c
        assert len(w) == 16 and sum(a + b - 2 for a, b in w) == 18
        for y, x in boundary(w).items():
            image[y] += c * x
    assert not any(raised.values())
    v = full[:-1] + ((5, 0), (3, 4))
    assert image[v] == -20
    print("weight 18 top invariant, selected boundary", image[v])


def test_ranges():
    qs = (0, 4, 9, 13)
    for k in range(3, 7):
        r = 4 * k - 6
        p = {3: (), 4: (), 5: (9, 12), 6: ()}[k]
        for d in (3 + 2 * k, 4 + 2 * k):
            s = d + 5 + r // 2
            if k == 6:
                assert s - 13 >= 16
            terms = [(q, n) for q in qs for n in p if q + n == s]
            assert terms == ([(13, 12)] if (k, d) == (5, 13) else [])
            print("k", k, "signed arity", d, "r", r, "n+q", s, "terms", terms)
    for q, n in [(13, 12), (9, 9)]:
        for j in range(2, 14):
            assert not (q - j in qs and n + j - 1 in (9, 12))
            assert not (q + j in qs and n - j + 1 in (9, 12))
    print("no incoming or outgoing edge at (13,12) or (9,9)")


if __name__ == "__main__":
    base()
    chain18()
    test_ranges()
