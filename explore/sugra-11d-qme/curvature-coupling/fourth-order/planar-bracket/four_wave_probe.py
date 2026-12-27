"""Four real frames selecting the sixth-order response of the binary Jacobiator."""

import sys
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

from sympy import Matrix, expand, symbols

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from edge_moments import atan

gaps = ((1, 3, 1), (2, 1, 3), (1, 2, 2), (1, 2, 3))


def invariant(x, y, z):
    l = x + 2 * y + z
    p = y * (x + y + z)
    q = (x + y) * (y + z)
    assert expand(q - p - x * z) == 0
    r = p + q
    t = p * p + p * q + q * q
    return (1, l * l, r, 6 * l**4 - 9 * l * l * r + 2 * t, l * l * r - 2 * t, q - p)


def products():
    x, y, z, v, b, c, d = symbols("X Y Z v L1 L2 L3")

    def profile(a):
        return 1 - b * a**2 * v + c * a**4 * v**2 - d * a**6 * v**3

    j = expand(profile(x + y + z) * profile(y) - profile(x + y) * profile(y + z))
    _, l2, r, A, B, f = invariant(x, y, z)
    expected = (-2 * b, 4 * c * l2 - (2 * c + b**2) * r, -d * A + b * c * B)
    for k, val in enumerate(expected, 1):
        assert expand(j.coeff(v, k) - f * val) == 0
    print("three Jacobi coefficients on generic gaps verified")
    mat = Matrix([invariant(*t) for t in gaps])
    for t, row in zip(gaps, mat.tolist(), strict=True):
        print("gaps", *t, "moments", *row)
    assert mat[:3, :3].det() == -60
    weights = Matrix([[1, 1, -1, -1]])
    assert weights * mat[:, :5] == Matrix([[0, 0, 0, -420, -60]])
    print("signed moments", *(weights * mat[:, :5]), "minor", mat[:3, :3].det())


def row(name, tag):
    entries = [
        s[len(tag) :]
        for s in (here / name).read_text().splitlines()
        if s.startswith(tag) and not s.startswith(tag + "+")
    ]
    (entry,) = entries
    return tuple(map(Q, entry.split()))


def bounds():
    b, d, e = row("edge_moments.log", "L1 and L2 ")
    e2 = row("edge_moments.log", "E2 1/10 ")
    e4 = row("edge_moments.log", "E4 ")
    ll, lh = [x / 10**20 for x in row("edge_six.log", "L3 times 10^20 ")]
    assert b == Q(1, 10)
    out = {}

    def record(name, data):
        out.setdefault(name, []).append(data)

    for t in [
        (16 * atan(5, 32) - 4 * atan(239, 13)) ** 2,
        (16 * atan(5, 33) - 4 * atan(239, 12)) ** 2,
    ]:
        c = d + e * t
        lower = (c * e2[1] + b * b * e2[2] - 4 * b * (e4[2] + t * e4[3])) / 3
        # At the extremal p+q=L²/2, the tree is bounded below by this number times L².
        assert 3 * c - b * b / 2 > 0
        determinant = 4 * c * Q(169, 12600) - (2 * c + b * b) * Q(19, 2268)
        assert determinant > 0
        record("angular determinant", determinant)
        omitted = 420 * lower - 60 * b * c
        assert omitted < 0
        record("without E6", omitted)
        record("real 5D without E6", -omitted / 4096)
        for l3 in (ll, lh):
            full = 420 * l3 - 60 * b * c
            assert full > 0
            record("full", full)
            record("real 5D full", -full / 4096)
    for name, vals in out.items():
        print(name, "times 10^15", floor(10**15 * min(vals)), ceil(10**15 * max(vals)))


if __name__ == "__main__":
    assert __debug__
    products()
    bounds()
