"""Exact ordinary-jet comparison with the polar basis of pure_bound.md."""

import json
from math import comb
from pathlib import Path
import runpy

from flint import fmpq

D = runpy.run_path(
    str(Path(__file__).resolve().parents[3] / "notes/reviews/2026-12-13-d4lift.py")
)
word, add, plus = (D[k] for k in ("word", "add", "plus"))


def apply(v, q, op="classical"):
    out = {}
    for m, c in v.items():
        for t, p in D[op](m, q).items():
            if (5, 0) not in t:
                add(out, t, c * fmpq(p.numerator, p.denominator))
    return out


def derivative(w):
    out = {}
    for m, c in w.items():
        for j, (k, d) in enumerate(m):
            word(out, m[:j] + ((k, d + 1),) + m[j + 1 :], c)
    return out


def divide(m, k):
    assert (k, 0) in m
    j = m.index((k, 0))
    return m[:j] + m[j + 1 :]


def solution(q, a, d, j):
    # Evaluate the two single-pole connecting maps, including signs.
    b = ((0, 0),) * a
    u, v = q
    assert d <= 1 or u + v == 0
    base = {
        b
        + ((1, i + 1), (2, d - i + 1)): fmpq(
            comb(d, i) * v**i * (-u) ** (d - i), (i + 1) * (d - i + 1)
        )
        for i in range(d + 1)
    }
    split = [{}, {}]
    for m, c in apply(base, q).items():
        k = 1 if (1, 0) in m else 2
        assert (3 - k, 0) not in m
        add(split[k - 1], divide(m, k), c)
    x, y = [
        {divide(t, 2 - i): p for t, p in apply(w, q).items()}
        for i, w in enumerate(split)
    ]
    assert x and not plus(x.copy(), y)
    assert not apply(y, q)
    if not d:
        X = {}
        word(X, b[2:] + ((1, 1), (3, 0), (2, 1), (4, 0)), a * (a - 1) * u * v)
        for i in (1, 2):
            word(X, b[1:] + ((i, 1), (i + 2, 0), (5, 1)), (2 * i - 3) * a * u * v)
        assert y == X
    for _ in range(j):
        y = derivative(y)
    assert not apply(y, q)
    return y


def basis(a, R, J):
    """All neutral relative inputs, with ordinary derivative order J-a."""
    for r in range(min(a, R) + 1):
        for p in range(r + 1):
            kinds = (
                [0] * (a - r)
                + [1] * p
                + [2] * (r - p)
                + [3] * p
                + [4] * (r - p)
                + [5] * (R - r)
            )

            def rec(w, d):
                if len(w) == len(kinds):
                    if not d:
                        yield w
                    return
                h = kinds[len(w)]
                minimum = w[-1][1] + int(h >= 3) if w and w[-1][0] == h else int(h == 5)
                for k in range(minimum, d + 1):
                    yield from rec(w + ((h, k),), d - k)

            yield from rec((), J - a)


def insert(tab, w):
    while w:
        p = max(w)
        if p not in tab:
            tab[p] = w
            return 1
        t = tab[p]
        plus(w, t, -w[p] / t[p])
    return 0


def test(a, J, q):
    q = tuple(q)
    n = J - a - 2
    solutions = [
        solution(q, a, d, n - d) for d in range(n + 1) if d <= 1 or sum(q) == 0
    ]
    tab = {}

    def rank(a, R):
        tab.clear()
        cols = r = 0
        for m in basis(a, R, J):
            r += insert(tab, apply({m: 1}, q))
            cols += 1
        return cols, r

    d2, r2 = rank(a, 2)
    d1, r1 = rank(a, 1)
    assert d2 - r2 - r1 == len(solutions)
    assert all(insert(tab, v.copy()) for v in solutions)
    h, g = rank(a - 2, 2)
    images = [apply(v, q, "two") for v in solutions]
    assert all(not apply(v, q) for v in images)
    r = sum(insert(tab, v) for v in images)
    if q == (1, 2):
        assert r == (len(solutions) if a >= 5 else int(n >= 1))
    return dict(
        a=a,
        J=J,
        q=q,
        columns=[d1, d2, h],
        classical_ranks=[r1, r2, g],
        H2=len(solutions),
        d2=r,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            [
                test(a, J, q)
                for a in (4, 5, 6, 8)
                for J in range(a + 2, a + 5)
                for q in ((1, 2), (1, 1), (1, -1))
            ],
            indent=2,
        )
    )
