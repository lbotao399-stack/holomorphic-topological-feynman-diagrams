"""Calibrated branch through m=12. No Lie cohomology assumed by this replay."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod


def data(k, w):
    """Vector count, determinant order, g power, derivatives on potentials."""
    assert w in range(1, 2 * k + 4, 2)
    h = 2 * k + 3 - w
    n = k + (w - 1) // 2
    return h, n, k // 3 + (w - 1) // 2, 5 * n + h - w


def check_inputs(k, loops, inputs, carry):
    # Aggregate over all choices of the two cubics and all form counts
    # on each inserted correction before discarding impossible contractions.
    states = {(0, 0, 0, 0, 0)}
    for i in inputs:
        options = [(w, *data(i, w)) for w in range(1, 2 * i + 4, 2)]
        states = {tuple(x + y for x, y in zip(a, b)) for a in states for b in options}
    edges = 6 * loops + 1
    checked = 0
    for w, h, n, g, derivatives in states:
        if min(h, w) < edges:
            continue
        h -= edges
        w -= edges
        hv, nv, gv, dv = data(k, w)
        assert (h, n + loops, g + carry, derivatives + 5 * loops) == (
            hv + 1,
            nv,
            gv,
            dv + 1,
        )
        checked += 1
    assert checked


def contacts(k):
    # Coefficients of Taylor derivatives at I. Divide by the normal
    # lambda^(k mod 3) u^(k//3). Carry counts factors of g/(14155776*pi^10).
    out = {}
    for loops in range(0, 2 * (k // 3) + 1, 2):
        vertices = 5 * loops + 2
        rest = k - 3 * (loops // 2)
        for length in range(min(vertices, rest) + 1):
            if not loops and length != 2:
                continue
            for marks in combinations_with_replacement(range(1, k), length):
                if sum(marks) != rest:
                    continue
                degree = sum(i % 3 for i in marks)
                carry, lam = divmod(degree, 3)
                u = loops // 2 + sum(i // 3 for i in marks) + carry
                assert (u, lam) == divmod(k, 3)
                sign = prod(-1 if i >= 3 else 1 for i in marks)
                factor = prod(factorial(v) for v in Counter(marks).values())
                out[loops, marks] = Fraction(sign, factor), carry
                check_inputs(k, loops, (0,) * (vertices - length) + marks, carry)
    print("order", k)
    for (loops, marks), (value, carry) in sorted(out.items()):
        print("  loops", loops, "marks", marks, "factor", value, "carry", carry)
    return out


def powers():
    # All auxiliary positive powers after matching through m=6.
    for m in range(13):
        for w in range((m + 1) % 2, m + 5, 2):
            n = (m + w - 1) // 2
            assert 0 <= n <= m + 1
            if m <= 6:
                assert n <= 7
    # Smallest even power containing an odd insertion in each operation.
    first = []
    for loops in (0, 2, 4):
        states = {(0, False)}
        for _ in range(5 * loops + 2):
            states = {
                (m + i, odd or i % 2 == 1)
                for m, odd in states
                for i in range(15)
                if i not in (1, 3, 5) and m + i <= 14
            }
        first.append(3 * loops + min(m for m, odd in states if odd and m % 2 == 0))
    assert first == [14, 20, 26]
    print("first even powers with an odd input", first)


def counts(k):
    p = 2 * k - 3
    solved, tests, extension = [], [], []
    for w in range(1, 2 * k + 4, 2):
        h, n, g, d = data(k, w)
        # transport derivative, density-kernel primitive, then d2
        assert d == 7 * k + 1 + (w - 1) // 2
        if h:
            assert data(k, w + 2) == (h - 2, n + 1, g + 1, d + 2 - 1)
        ordinary = h + 1 + 5
        assert 5 * p == 2 * (d + 1 - w) - 2 * ordinary - w
        if n <= 8:
            solved.append(w)
        elif ordinary <= 7 or (
            ordinary == 8 and w <= p + 6 and (w - p) % 2 == 0
        ):
            extension.append(w)
        else:
            tests.append((n, w, ordinary))
    print("order", k, "through n=8", solved, "test (n,w,h+5)", tests, "tail", extension)
    return solved, tests, extension


if __name__ == "__main__":
    powers()
    assert contacts(4) == {
        (0, (1, 3)): (-1, 0),
        (0, (2, 2)): (Fraction(1, 2), 1),
        (2, (1,)): (1, 0),
    }
    assert contacts(5) == {
        (0, (1, 4)): (-1, 0),
        (0, (2, 3)): (-1, 0),
        (2, (2,)): (1, 0),
        (2, (1, 1)): (Fraction(1, 2), 0),
    }
    assert contacts(6) == {
        (0, (1, 5)): (-1, 1),
        (0, (2, 4)): (-1, 1),
        (0, (3, 3)): (Fraction(1, 2), 0),
        (2, (3,)): (-1, 0),
        (2, (1, 2)): (1, 1),
        (2, (1, 1, 1)): (Fraction(1, 6), 1),
        (4, ()): (1, 0),
    }
    assert counts(4) == ([1, 3, 5, 7, 9], [], [11])
    assert counts(5) == ([1, 3, 5, 7], [(9, 9, 10)], [11, 13])
    assert counts(6) == (
        [1, 3, 5],
        [(9, 7, 14), (10, 9, 12), (11, 11, 10)],
        [13, 15],
    )
