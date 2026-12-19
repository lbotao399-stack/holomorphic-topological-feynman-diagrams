"""Exceptional quintics and the minimum derivative degree on the Cartan."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import sys

import sympy as sp

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "subject/physics/d8/roots"))
from cartan import root_triples  # noqa: E402


def pair(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True)) + 2 * v[-1] * w[-1]


def roots(exceptional):
    # Coordinates for diag(1,1,1,1,1,3), twice the roots.
    data = set()
    for i, j in combinations(range(5), 2):
        for u, v in product((1, -1), repeat=2):
            root = [0] * 6
            root[i], root[j] = 2 * u, 2 * v
            data.add(tuple(root))
    if exceptional:
        for values in product((1, -1), repeat=5):
            data.add((*values, prod(values)))
    assert len(data) == (72 if exceptional else 40)
    for v in data:
        assert pair(v, v) == 8
        for w in data:
            k, r = divmod(pair(w, v), 4)
            assert r == 0
            assert tuple(a - k * b for a, b in zip(w, v, strict=True)) in data
    return data


def quintics():
    coords = sp.symbols("x1:6") + (sp.Symbol("z"),)

    def basis(values):
        x, z = values[:-1], values[-1]
        quadratic = sum(t * t for t in x)
        return sp.Matrix(
            [
                prod(x),
                z * sum(t**4 for t in x),
                z * quadratic**2,
                z**3 * quadratic,
                z**5,
            ]
        )

    shift = pair(coords, (1,) * 6) / 4
    original = basis(coords)
    diff = original - basis([x - shift for x in coords])
    letters = sp.symbols("a b c d e")
    eq = sp.Poly(diff.dot(sp.Matrix(letters)), *coords).coeffs()
    matrix = sp.linear_eq_to_matrix(eq, letters)[0]
    coeff = sp.Matrix([-8, -2, 1, -2, 3])
    assert matrix.rank() == 4 and matrix * coeff == sp.zeros(matrix.rows, 1)
    print("spin reflection rank", matrix.rank(), "invariant", tuple(coeff))
    return coords, original[0], original.dot(coeff)


def plane(data, x, y):
    total = 0
    for (a, b, _), weight in root_triples(data, dict.fromkeys(data, 2)):
        area = Fraction(pair(a, x) * pair(b, y) - pair(a, y) * pair(b, x), 4)
        total += weight * area**4
    # Independent ordered summation. Each root has squared length 2.
    all_pairs = 0
    for a, b in product(data, repeat=2):
        if tuple(u + v for u, v in zip(a, b, strict=True)) in data:
            all_pairs += (pair(a, x) * pair(b, y) - pair(a, y) * pair(b, x)) ** 4
    assert Fraction(all_pairs, 12 * 4**4) == total
    return total


def check_quintics():
    coords, pf, exceptional = quintics()
    x = (1, 0, 0, 0, 0, 0)
    for name, poly, y, expected in (
        ("D5", pf, (0, 1, 0, 0, 0, 0), 12),
        ("E6", exceptional, (0, 1, 1, 1, 0, 0), 144),
    ):
        data = roots(name == "E6")
        bare = plane(data, x, y)
        assert bare == expected
        t = sp.Symbol("t")
        values = dict(
            zip(coords, [a + t * b for a, b in zip(x, y, strict=True)], strict=True)
        )
        grad = [sp.Poly(sp.diff(poly, i).xreplace(values), t) for i in coords]
        pairings = [
            sum((-1) ** j * g.nth(j) * g.nth(4 - j) / comb(4, j) for j in range(5))
            for g in grad
        ]
        assert not any(pairings)
        print(
            name, "bare", bare, "derivatives", [g.as_expr() for g in grad], "tree zero"
        )


def minimum_degree():
    # At equality in the derivative bound there is one symbol per free
    # momentum. Substituting the negative total makes a repeated column.
    # The equations identify coefficients up to alternating sign.
    for slots in range(1, 7):
        unseen = set(product(range(4), repeat=slots))
        dimension = 0
        while unseen:
            a = next(iter(unseen))
            orbit = {a: 1}
            todo = [a]
            zero = False
            while todo:
                v = todo.pop()
                for i in range(slots - 1):
                    w = list(v)
                    w[i], w[-1] = w[-1], w[i]
                    w = tuple(w)
                    if w in orbit:
                        if orbit[w] != -orbit[v]:
                            zero = True
                    else:
                        orbit[w] = -orbit[v]
                        todo.append(w)
            dimension += not zero
            unseen.difference_update(orbit)
        assert dimension == comb(4, slots)
        print("free momenta", slots, "minimal degree tensor dimension", dimension)
    assert [(r, 10 - r) for r in range(1, 10) if r - 1 <= 4 and 9 - r <= 4] == [(5, 5)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    minimum_degree()
    check_quintics()
