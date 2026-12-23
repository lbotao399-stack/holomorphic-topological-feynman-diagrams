"""Tests for the affine mixed charts, the double root, and the pure cube."""

import runpy
from itertools import product
from pathlib import Path

adj = runpy.run_path(str(Path(__file__).with_name("adjacent.py")))
W = (3, 3, 2, 2, 4)
base = [((0, 0), 1), ((1, 1), 1), ((2, 4), 2)]


def charts():
    for a, b, c, d in product(range(-3, 4), repeat=4):
        I = c**2 - 3 * b * d
        J = 2 * c**3 - 9 * b * c * d + 27 * a * d**2
        minors = (6 * a * c - 2 * b**2, 9 * a * d - b * c, -2 * I)
        assert 2 * c * I + 3 * d * minors[1] == J
        assert 6 * c**2 * 3 * d - 9 * (2 * c**2 * d + b * 3 * d**2) + 27 * b * d**2 == 0
        assert (
            9 * (b * c * d + 3 * a * d**2) - 24 * b * c * d + 2 * c**3 + 6 * b * c * d
            == J
        )
        if any(minors) and not (I or J):
            assert c == d == 0 and b != 0
    print("J, derivative on the shear, translation minors checked", 7**4)
    x, y, t, z = 30, 21, 18, 39
    assert 2 * x == y + z == 2 * y + t
    w = 2 * x + z
    assert 2 * (w - 30) == 2 * x + y + t + z
    poles = (z + t, z + 2 * t, y + t, z + y + 2 * t, z + 3 * t)
    print("passive weights", *(p - w for p in poles))
    assert min(z + x + 2 * t, z + 4 * t, 2 * x + 3 * t, 6 * t) > w


def samples():
    for coeffs in [(1, 0, 0, 1), (2, -3, 3, -1), (0, 1, 0, 0), (0, 0, 0, 1)]:
        _a, b, c, d = coeffs
        assert c * c == 3 * b * d
        terms = base + [
            ((2,) * (3 - j) + (3,) * j, 2 * u) for j, u in enumerate(coeffs)
        ]
        defects = []
        for k in range(-4, 13):
            n, r = adj["rank"](adj["vectors"](W, k, terms))
            s = adj["rank"](adj["forms"](W, k + sum(W) - 10, terms))[1]
            defects.append(n - r - s)
        print("cubic", *coeffs, "vector homology dimensions", *defects)
        if coeffs == (0, 0, 0, 1):
            assert defects[4 + 4] > 0
        else:
            assert not any(defects)


if __name__ == "__main__":
    charts()
    samples()
