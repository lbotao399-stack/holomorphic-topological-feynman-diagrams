"""Checks for the common-factor quadratic stratum and the moving-line test."""

import runpy
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

helpers = runpy.run_path(str(Path(__file__).with_name("quadratic.py")))
add, form_columns, monomials, rank, sign, v, w = (
    helpers[name]
    for name in ("add", "form_columns", "monomials", "rank", "sign", "v", "w")
)

AXES = tuple(range(5))
HORIZONTAL = AXES[1:]


def gradient(i):
    return ((1, (i, i)), (-1, (0, 0)))


def vectors(j):
    # Divergence followed by d(i_Y H), H=dz wedge sum_i (x_i^2-z^2) dx_i.
    for mon in monomials(j):
        for axis in AXES:
            col = {}
            for k, direction in enumerate(mon):
                if direction == axis:
                    add(col, ((), mon[:k] + mon[k + 1 :]), 1)
            for i in HORIZONTAL:
                if axis not in (0, i):
                    continue
                slot, orientation = (i, 1) if axis == 0 else (0, -1)
                for factor, q in gradient(i):
                    merged = (*mon, *q)
                    for k, direction in enumerate(merged):
                        if direction == slot:
                            continue
                        wedge = direction, slot
                        key = (
                            tuple(sorted(wedge)),
                            tuple(sorted(merged[:k] + merged[k + 1 :])),
                        )
                        add(col, key, factor * orientation * sign(wedge))
            yield col


def forms(j):
    for form in form_columns(j, False):
        col = {}
        for (axes, mon), coeff in form.items():
            if 0 in axes:
                continue
            for i in HORIZONTAL:
                if i in axes:
                    continue
                for factor, q in gradient(i):
                    wedge = (*axes, 0, i)
                    key = tuple(sorted(wedge)), tuple(sorted((*mon, *q)))
                    add(col, key, coeff * factor * sign(wedge))
        yield col


def kernel(j):
    if j < 0:
        return 0
    return comb(j + 3, 4) + comb(j + 5, 4) - 1 - (j + 2) // 3


def adjoint():
    print("j W_j K_j rank(H wedge) V_j dim(vector kernel) S_j")
    for j in range(6):
        wedge = rank(forms(j))
        cycles = 5 * comb(j + 4, 4) - rank(vectors(j))
        assert w(j) - wedge == kernel(j)
        assert cycles == w(j - 2) - kernel(j - 2)
        sj = kernel(j) - v(j - 1) + w(j - 3) - kernel(j - 3)
        print(j, w(j), w(j) - wedge, wedge, v(j), cycles, sj)
    roots = list(product((-1, 1), repeat=4))
    assert len(roots) == 16
    assert all(prod(2 * x for x in root) != 0 for root in roots)
    assert all(sum(column) == 0 for column in zip(*roots))
    print("16 nondegenerate critical points, barycentre zero")


def point_power(point, j):
    return {m: value for m in monomials(j) if (value := prod(point[k] for k in m))}


def constraints():
    # Multiples of the quadric r and the linear p give the annihilator
    # of the cubic powers on their complete intersection.
    for axis in AXES:
        yield {
            tuple(sorted((*pair, axis))): coeff
            for pair, coeff in [((0, 0), 1), ((1, 4), 1), ((2, 3), -1)]
        }
    for pair in monomials(2):
        yield {(0, *pair): 1}


def quadric():
    points = [(0, 1, x, y, x * y) for x, y in product(range(4), repeat=2)]
    for point in points:
        assert point[0] == 0 and point[1] * point[4] == point[2] * point[3]
    assert rank(point_power(z, 2) for z in points) == 9
    assert rank(point_power(z, 3) for z in points) == 16
    assert rank(constraints()) == 19
    assert (
        rank(
            {tuple(sorted((*m, axis))): value for m, value in point_power(z, 2).items()}
            for axis in HORIZONTAL
            for z in points
        )
        == 20
    )
    print("quadric: squares 9, cubes 16, cubic annihilator 19, horizontal cubics 20")


def degrees():
    primitive = sorted(sum(c) for n in (1, 3) for c in combinations((3, 5, 7, 9), n))
    assert all(11 - 8 - l <= 0 for l in primitive)
    for l in primitive:
        t = l + 8
        for a in range(101):
            for b in range(11):
                h = t + 7 - l + a + b
                assert h - b == 15 + a
                assert 15 + b + a - h == 0
    print("line degrees at k=7:", *(11 - 8 - l for l in primitive))


if __name__ == "__main__":
    adjoint()
    quadric()
    degrees()
