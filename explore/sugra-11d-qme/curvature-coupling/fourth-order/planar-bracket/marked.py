"""Marked heat calculation, including a direct test against the five-input vertex."""

import subprocess
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root))
sys.path.insert(0, str(root / "third-order/constant-forms/planar-nine"))

import completion as vertex
from flat_vertex import dot, scaled, total, volume
from theta import SHAPES


def test_insertion():
    basis = [tuple(int(i == j) for j in range(5)) for i in range(5)]
    k, ell, u, v, w = basis
    pairs = [
        (u, w, v, w),
        (u, v, v, w),
        (total(u, w), total(v, w), total(v, u), total(w, scaled(2, v))),
    ]
    tested = 0
    for q, a, r, b in pairs:
        factor = volume(k, ell, q, r, a) * volume(k, ell, q, r, b)
        for i, j, h in product(basis, repeat=3):
            left = right = 0
            for s, t in product((-1, 1), repeat=2):
                p, d = scaled(s, q), scaled(t, r)
                m = scaled(-1, total(p, d, k, ell))
                legs = [(p, a), (d, b), (m, h)]
                left += vertex.three_potentials([(k, i), (ell, j)], legs)
                right += vertex.five_potentials_times_five(
                    [], [(k, i), (ell, j), *legs]
                )
            m = scaled(-1, total(k, ell))
            assert left == 4 * factor * (dot(m, i) * dot(h, j) - dot(m, j) * dot(h, i))
            assert right == 20 * factor * volume(k, i, ell, j, h)
            tested += 1
    print("J3,J5 two-normal projections per vertex", tested)


def jacobi(y):
    t = 1, -2, -y

    def j(a, b):
        return sum(t[i] ** a * (t[i - 2] - t[i - 1]) ** b for i in range(3))

    return j(1, 9) + j(9, 1), j(3, 7) + j(7, 3), j(5, 5)


def replay(binary):
    weighted = {3: F(), 4: F()}
    for shape, scalar, symmetry in SHAPES:
        rows = subprocess.check_output([binary, shape], text=True).splitlines()
        assert len(rows) == 2
        for y, row in zip(weighted, rows):
            key, p, count, live, controls, passed, mean = row.split()
            assert key == shape and int(p) == y
            assert int(count) >= int(live) > 0 and int(controls) >= int(passed) > 0
            weighted[y] += F(mean) / (scalar * symmetry)
            print(*row.split(), flush=True)
    print("weighted", *weighted.values())
    a, b, c = jacobi(3)
    d, e, f = jacobi(4)
    assert a * e != b * d
    # H uses -tr(M^2)/2 from J, V=72 and the negative heat prefactor.
    h, k = (24 * value for value in weighted.values())
    d19, d37 = (e * h - b * k) / (a * e - b * d), (a * k - d * h) / (a * e - b * d)
    print("J19,J37,j55", (a, b, c), (d, e, f))
    print("scaled H per tr(M^2) tr(M^3)^2", h, k)
    print("marked coefficients", d19, d37)
    assert d19 == F(6200209, 91662070500)
    assert d37 == -F(1, 2) * -F(323, 675675)
    for j19, j37, j55, heat in ((a, b, c, h), (d, e, f, k)):
        assert j19 * F(1, 4480) + j37 * F(3, 1120) + j55 * F(9, 1600) == 0
        assert j19 * d19 + j37 * d37 - heat == 0  # physical T = -H
    print("two normal invariants, two planar coordinates, residual zero")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test_insertion()
    replay(sys.argv[1])
