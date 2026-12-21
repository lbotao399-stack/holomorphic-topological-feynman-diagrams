"""Oh–Zhou (38), (119). Exact pullback, graph ranks and one ordered cubic routing."""

import sys
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from oh_zhou import difference, propagator, wedge


def form(i):
    return [{(3 * i + j,): 1} for j in range(3)]


def position_wedge(positions):
    n = len(positions)
    answer = {(): 1}
    for i in range(n):
        j = (i + 1) % n
        x = [u - v for u, v in zip(positions[i], positions[j])]
        dx = [difference(u, v) for u, v in zip(form(i), form(j))]
        answer = wedge(answer, propagator(x, dx))
    return answer


def square():
    # Three independent edges. Keep the fourth differential, including its sign.
    x = sp.Matrix(3, 3, sp.symbols("x:9"))
    values = x.tolist()
    differentials = [form(i) for i in range(3)]
    values.append([-sum(x[:, j]) for j in range(3)])
    differentials.append([{(3 * i + j,): -1 for i in range(3)} for j in range(3)])
    answer = {(): 1}
    for v, dv in zip(values, differentials):
        answer = wedge(answer, propagator(v, dv))
    for j in range(9):
        key = tuple(i for i in range(9) if i != j)
        assert sp.expand(answer[key] + (-1) ** j * x[j] * x.det()) == 0
    print(
        "symbolic square | coefficients of -det times radial contraction", len(answer)
    )

    # Work directly in the 12 position coordinates, without grounding a vertex.
    points = [(1, 1, 1), (0, 1, 1), (0, 0, 1), (0, 0, 0)]
    direct = position_wedge(points)
    frame = sp.zeros(12, 8)
    for j, axis in enumerate([1, 2, 5, 3, 6, 7, 0, 4]):
        for i in range(axis // 3 + 1):
            frame[3 * i + axis % 3, j] = 1
    value = sum(c * frame.extract(key, range(8)).det() for key, c in direct.items())
    assert value == -1
    d2 = [
        sum((u - v) ** 2 for u, v in zip(points[i], points[(i + 1) % 4]))
        for i in range(4)
    ]
    assert d2 == [1, 1, 1, 3]
    print("position pullback | numerator", value, "| squared distances", d2)
    assert sp.simplify(value / sp.sqrt(prod(d2)) ** 5 + 1 / (9 * sp.sqrt(3))) == 0

    # Every subset of four cube vertices, with all three cyclic orderings.
    counts = [0, 0]
    for points in combinations(product(range(2), repeat=3), 4):
        rank = sp.Matrix([[1, *p] for p in points]).rank()
        for rest in permutations(points[1:]):
            if rest[0] > rest[-1]:
                continue
            w = position_wedge((points[0], *rest))
            assert bool(w) == (rank == 4)
            counts[bool(w)] += 1
    print("cube | planar zero, nonplanar nonzero", counts)
    assert counts == [36, 174]


def cycles():
    # Compute the stacked edge contractions directly in position coordinates.
    # The row space on each edge is the annihilator of its direction.
    count = 0
    for n in range(2, 11):
        for dimension in range(1, 4):
            points = [
                tuple(i**j if j <= dimension else 0 for j in (1, 2, 3))
                for i in range(n)
            ]
            matrix = sp.zeros(3 * n)
            for i in range(n):
                j = (i + 1) % n
                t, z, w = [a - b for a, b in zip(points[i], points[j])]
                block = sp.Matrix([[0, w, -z], [-w, 0, t], [z, -t, 0]])
                rows = slice(3 * i, 3 * i + 3)
                matrix[rows, rows] = block
                matrix[rows, 3 * j : 3 * j + 3] = -block
            full = min(dimension, n - 1) == 3
            assert matrix.rank() == 2 * n - 3 + min(dimension, n - 1)
            if n <= 5:
                assert bool(position_wedge(points)) == full
            count += 1
    print("direct position ranks | cycle lengths 2..10", count)


def cubic():
    points = [(1, 2, 1), (0, 1, 1), (0, 1, 0), (0, 0, 0)]
    w = position_wedge(points)
    for i, slot in enumerate([0, 0, 1, 2]):
        w = wedge(w, form(i)[slot])
    assert w == {tuple(range(12)): 1}

    # Differentiate each scalar kernel at opposite ends before evaluating.
    t, z, zb, u, ub = sp.symbols("t z zb w wb")
    d = t**2 + z * zb + u * ub
    deriv = (-sp.hessian(d ** (-sp.Rational(5, 2)), (z, u))).applyfunc(sp.factor)
    edges = []
    for i in range(4):
        dt, dz, dw = [a - b for a, b in zip(points[i], points[(i + 1) % 4])]
        edges.append(deriv.subs({t: dt, z: dz, zb: dz, u: dw, ub: dw}))
    # bits select the derivative on the incoming edge at each vertex
    total = 0
    for bits in product(range(2), repeat=4):
        total += (-1) ** sum(bits) * prod(
            edges[i][1 - bits[i], bits[(i + 1) % 4]] for i in range(4)
        )
    assert sp.simplify(total - (sp.Rational(35, 4) ** 4) / sp.sqrt(12) ** 9) == 0
    print("cubic routing | external dt,dt,dzbar,dwbar | 16 choices", total)


if __name__ == "__main__":
    square()
    cycles()
    cubic()
