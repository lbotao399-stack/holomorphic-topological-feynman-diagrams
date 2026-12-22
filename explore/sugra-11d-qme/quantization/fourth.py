"""Filtered current comparison, contact coefficients, and the fourth lift."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, factorial, prod
from pathlib import Path

WALL = Path(__file__).resolve().parent / "wall"


def spin():
    current = Counter({0: 1})
    for _ in range(5):
        step = Counter()
        for j, d in current.items():
            for k in range(abs(j - 1), j + 2):
                step[k] += d
        current = step
        if _ >= 1:
            q = _ + 1
            print(
                "simple factor",
                q,
                "nested trees",
                factorial(q - 2),
                "invariants",
                current[0],
            )
            assert current[0] == (0, 0, 1, 1, 3, 6)[q]


def marked(n):
    # n active factors, two letters contribute one unmarked current.
    observed = set()
    for label, degree, minimum in (
        ("cokernel", 2 * n + 4, 4),
        ("kernel", 2 * n + 5, 6),
    ):
        for b in range(1, n + 1):
            if b * minimum + 2 * (n - b) > degree:
                break
            for sizes in combinations_with_replacement(range(minimum, 8), b):
                h = degree - sum(sizes) - 2 * (n - b)
                if h < 0 or (label == "cokernel" and 5 in sizes):
                    continue
                assert h <= 2 and 2 + h + 1 <= 5
                observed.add((label, sizes, n - b, h))
                print(n, label, sizes, "currents", n - b, "vector degree", h)
                if not h:
                    # q is the total scalar count, two per current.
                    w = n - b
                    cols = min(
                        sum(min(2, k) for k in (n - j, n - j, n - w + j, n - w + j))
                        for j in range(w // 2 + 1)
                    )
                    assert cols > degree - 2 * w - 2
    assert observed == {
        ("kernel", (6,), n - 1, 1),
        ("kernel", (7,), n - 1, 0),
        ("cokernel", (4,), n - 1, 2),
        ("cokernel", (6,), n - 1, 0),
        ("cokernel", (4, 4), n - 2, 0),
    }


def ranks(filename):
    lines = (WALL / filename).read_text().splitlines()
    counts = {}
    for line in lines[1:]:
        vals = list(map(int, line.split()))
        if len(vals) == 7:
            h, r, src, rows, a, aug, rank = vals
            key = (r,)
            assert aug - a == rank
        else:
            h, r, s, sym, raw, pf, rows, a, b, c, aug, rank = vals
            src = raw - pf
            key = (r, s, sym)
            assert aug - a + b - c == rank and a >= b - c
        assert rank >= 0 and aug <= rows
        assert counts.get((key, h - 1), 0) + rank == src
        counts[key, h] = rank
    print(filename, len(lines) - 1, "rank sums saturated")


def contacts():
    # Scalar exponents in the normal form lambda^a u^b times
    # (g/(14155776*pi^10))^r. Entries use the signed action.
    terms = {0: (0, 0, 1), 1: (1, 0, 1), 2: (2, 0, 1), 3: (0, 1, -1), 4: (1, 1, -1)}
    outputs = {}
    for k in (4, 5, 6):
        out = {}
        for loops in (0, 2, 4):
            vertices = 5 * loops + 2
            rest = k - 3 * (loops // 2)
            if rest < 0:
                continue
            for p in combinations_with_replacement(terms, vertices):
                if sum(p) != rest or (not loops and 0 in p):
                    continue
                mult = Counter(i for i in p if i)
                coef = Fraction(
                    prod(terms[i][2] for i in p),
                    prod(factorial(t) for t in mult.values()),
                )
                a = sum(terms[i][0] for i in p)
                b = loops // 2 + sum(terms[i][1] for i in p) + a // 3
                assert a % 3 + 3 * b == k
                out[loops, tuple(i for i in p if i)] = (coef, a // 3)
                edges = vertices - 1 + loops
                assert sum(3 + 2 * i for i in p) - 2 * edges == 4 + 2 * k
                assert comb(vertices, len(mult)) > 0
        outputs[k] = out
        for key, (coef, gpower) in out.items():
            print(
                "order",
                k,
                "loops and insertions",
                key,
                "coefficient",
                coef,
                "calibration powers",
                gpower,
            )
    assert outputs[4] == {
        (0, (1, 3)): (-1, 0),
        (0, (2, 2)): (Fraction(1, 2), 1),
        (2, (1,)): (1, 0),
    }
    assert outputs[5] == {
        (0, (1, 4)): (-1, 0),
        (0, (2, 3)): (-1, 0),
        (2, (2,)): (1, 0),
        (2, (1, 1)): (Fraction(1, 2), 0),
    }
    assert outputs[6] == {
        (0, (2, 4)): (-1, 1),
        (0, (3, 3)): (Fraction(1, 2), 0),
        (2, (3,)): (-1, 0),
        (2, (1, 2)): (1, 1),
        (2, (1, 1, 1)): (Fraction(1, 6), 1),
        (4, ()): (1, 0),
    }


def lift():
    for m in range(1, 9):
        for w in range((m + 1) % 2, m + 4, 2):
            n = (m + w - 1) // 2
            if m <= 6:
                assert n <= 7
            if n == 7:
                assert (m, w, m + 4 - w) in ((6, 9, 1), (7, 8, 3), (8, 7, 5))
            if n >= 8 and m == 8:
                assert m + 9 - w <= 8
    for w in range(1, 12, 2):
        h = 11 - w
        n = (7 + w) // 2
        d = 5 * n + h - w
        assert d == 29 + (w - 1) // 2
        assert 2 * d - 2 * (h + w) - w == 35
        assert d + 1 == 5 * n + h + 1 - w
        if h:
            assert d + 2 == 5 * (n + 1) + h - 1 - (w + 2)
        print("fourth lift w,h,g exponent,d,n", w, h, (w + 1) // 2, d, n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    spin()
    for n in (7, 8):
        marked(n)
    for filename in ("isotropy.log", "isotropy7.log", "isotropy5.log", "isotropy8.log"):
        ranks(filename)
    contacts()
    lift()
