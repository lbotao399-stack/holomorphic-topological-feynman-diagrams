"""Rank constraints at even and odd orders, with a fifth-order check."""

from collections import Counter
from itertools import combinations, permutations
import json
import sys

from components import (
    BASE,
    CTX,
    fifth,
    load,
    N,
    t,
    u,
    v,
    w,
    x,
    y,
    z,
    brackets,
    fmpq,
    k2,
    k3,
    k4,
    k5,
    a2,
    read_poly,
    ratio,
)

sys.path.insert(0, str(BASE))
import calculate

WORDS = tuple((0,) + x for x in permutations((1, 2, 3)))
K = ((0, 2, 1, 3), (0, 3, 2, 1), (0, 1, 3, 2))


def test_patterns():
    counts = Counter()
    for shape in calculate.SHAPES:
        for k in range(7):
            for slots in combinations(range(6), k):
                graph = calculate.original_colour(shape, slots)
                q = {(m, k + d): int(a) for m, p in graph.items() for d, a in p.items()}
                for (tr, d), a in q.items():
                    assert 0 <= d <= k + 3 - len(tr) and d % 2 == (k + len(tr) - 1) % 2
                    rev = tuple((j[0],) + tuple(reversed(j[1:])) for j in tr)
                    assert q[rev, d] == (-1) ** k * a
                if k % 2:
                    assert all(d >= 3 and len(m) == 1 for m, d in q)
                else:

                    def coeff(j, d):
                        i = K[j]
                        term = (i,) if d % 2 == 0 else ((0, i[2]), tuple(sorted((i[1], i[3]))))
                        return q.get((term, d), 0)

                    s = [sum(coeff(j, d) for j in range(3)) for d in range(3)]
                    assert s[0] == 0 and s[1] == 6 * s[2]
                    assert len({coeff(j, 0) + coeff(j, 1) for j in range(3)}) == 1
                counts[k] += 1
    return sorted(counts.items())


def bounds():
    rows = []
    for h in range(1, 13):
        # A basis of alternating representatives consists of the differences
        # of monomials swapped by the transposition exchanging slots 2 and 3.
        a = sum(1 for x in range(h + 1) for y in range(h - x + 1) if x > y)
        b = sum(1 for x in range(h + 1) for y in range(h - x + 1) if x > y > h - x - y)
        assert a == (h + 1) ** 2 // 4 and b == (h * h + 3) // 12
        rows.append([h, 2 * h * a - b, h * a])
    return rows


def trees(i):
    q = {r: CTX.constant(0) for r in WORDS}
    # Ordinary 2,2 shuffles. The two parities differ, so no double trace.
    for a, b in combinations(range(4), 2):
        c, d = [j for j in range(4) if j not in (a, b)]
        sign = (-1) ** (a + b - 1)
        beta = sign * brackets[a, b] ** i * brackets[c, d] ** (5 - i)
        for j, k in ((a, b), (b, a)):
            for l, m in ((c, d), (d, c)):
                r = (j, k, l, m)
                r = r[r.index(0) :] + r[: r.index(0)]
                q[r] += beta * ((-1) ** (i + 1) if j == b else 1) * ((-1) ** i if l == d else 1)
    return q


def detector(q):
    return q[0, 1, 2, 3].subs({"u": 3, "v": 1, "w": -1})


def marked():
    old = load("../order-five/known_terms.json")
    q = {r: CTX.constant(0) for r in WORDS}
    weights = {"3": k3, "2+1": k2, "1+1+1": a2}
    for part, g in old["total"].items():
        for tr, p, (i, j, k), a, b in g["coefficients"]:
            assert len(tr) == 1 and i + j + k == 5
            factor = weights[part] * N**p if p >= 0 else weights[part] // N ** (-p)
            if p < 0:
                assert factor * N ** (-p) == weights[part]
            q[tuple(tr[0])] -= factor * fmpq(a, b) * x**i * y**j * z**k
    assert -detector(q) == read_poly(old["normalized_theta_detector"])
    for i, mult, d in [(0, k5, -30), (1, k4, 14), (2, k2 * k3, -4)]:
        r = trees(i)
        assert detector(r) == d
        for a, b in r.items():
            q[a] -= mult * b
    assert detector(q) == sum(
        N ** int(i) * (fmpq(a) + fmpq(b) * t)
        for i, (a, b) in fifth["four_loop_total_divided_by_pi_squared"].items()
    )

    def coeff(i, k):
        return sum(
            z * t ** int(j[1])
            for j, z in q[K[0]].to_dict().items()
            if j[0] == i and tuple(j[2:]) == k
        )

    rows = []
    A = B = 0
    for i in (2, 4):
        a = coeff(i, (1, 4, 0))
        b = coeff(i, (3, 2, 0))
        A += a * N**i
        B += b * N**i
        rows.append([ratio(a), ratio(b)])
    for word, U, V, W in zip(K, (u, -v, -w), (v, w, u), (w, u, v)):
        assert q[word] == U * (A * (V**4 - W**4) + B * U**2 * (V**2 - W**2))
        assert q[word] == -q[(0, word[3], word[2], word[1])]
    return rows


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                theta_by_odd_count=test_patterns(),
                bounds_h_even_odd=bounds(),
                marked_rows_rank_two_four=marked(),
            ),
            indent=2,
        )
    )
