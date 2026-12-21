"""Planar Hamiltonians in the strict curvature action. Exact coefficients."""

import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
BASIS = HERE.parent / "rank-four"
THETA = HERE.parents[1] / "third-order" / "constant-forms" / "planar-nine"
KERNEL = 1024 * 24**3

sys.path.insert(0, str(BASIS))
import eleventh as e

r = e.r


def inputs(k):
    """Hessian H = alpha e0^2 + beta e1^2 + gamma (e0+e1)^2."""
    for i in range(2 * k + 1):
        for j in range(2 * k - i + 1):
            l = 2 * k - i - j
            p = (
                ((1, 0, 0, 0),) * i
                + ((0, 1, 0, 0),) * j
                + ((1, 1, 0, 0),) * l
                + ((0, 0, 1, 0), (0, 0, 0, 1))
            )
            yield (i, j, l), p + (r.minus(r.plus(p)),)


def eleventh(exe, points):
    lines = []
    for book in (e.L, e.R, e.pairs):
        lines.append(str(len(book)))
        lines.extend(" ".join(map(str, row)) for row in book)
    lines.append(str(len(points)))
    for p in points:
        minors = [r.det(tuple(p[i] for i in edge)) for edge in e.E]
        assert max(map(abs, minors)) <= 8
        lines.append(" ".join(map(str, minors)))
    rows = subprocess.check_output([exe], text=True, input="\n".join(lines) + "\n")
    for line in rows.splitlines():
        values = list(map(int, line.split()))
        assert len(values) == len(e.coefficients) == 223
        yield r.dot(e.coefficients, values)


def hessians(folder):
    e.check_masks()
    r.executable = folder / "ninth"
    for name in ("ninth", "eleventh"):
        subprocess.run(
            [
                "clang++",
                "-O3",
                "-std=c++17",
                "-ftrapv",
                BASIS / (name + ".cpp"),
                "-o",
                folder / name,
            ],
            check=True,
        )
    for k in range(1, 5):
        masks, points = zip(*inputs(k))
        if k == 1:
            values = list(map(r.J, points))
        if k == 2:
            values = list(map(r.K, points))
        if k == 3:
            assert max(abs(m) for p in points for m in r.dets(p)) <= 6
            lookup = r.bs(points)
            values = [-lookup[p] for p in points]
        if k == 4:
            values = [-v for v in eleventh(folder / "eleventh", points)]
        coefficient = Fraction(6**k, factorial(2 * k + 1))
        actual = {}
        for powers, value in zip(masks, values, strict=True):
            actual[powers] = Fraction(value, prod(map(factorial, powers)))
        variables = sp.symbols("alpha beta gamma")
        determinant = sum(x * y for x, y in combinations(variables, 2))
        expected = sp.Poly(coefficient * determinant**k, *variables).as_dict()
        assert {m: x for m, x in actual.items() if x} == expected
        print(
            "order",
            k,
            "Hessian coefficients",
            len(actual),
            "nonzero",
            len(expected),
            "multiplier",
            coefficient,
        )


def moyal():
    w, z, eps = sp.symbols("w z eps")

    def commutator(p, q):
        terms = []
        for n in range(1, min(sp.total_degree(p), sp.total_degree(q)) + 1, 2):
            value = sum(
                (-1) ** j * comb(n, j) * p.diff(w, n - j, z, j) * q.diff(z, n - j, w, j)
                for j in range(n + 1)
            )
            terms.append((eps / 2) ** (n - 1) * value / factorial(n))
        return sp.expand(sum(terms))

    left = commutator(w**3, z**4)
    right = commutator(w * z**2, w**2 * z**2)
    assert left == 12 * w**2 * z**3 + 6 * eps**2 * z
    assert right == -2 * w**2 * z**3 + eps**2 * z
    assert left + 6 * right == 12 * eps**2 * z
    print("detector", left + 6 * right, "vector", -(left + 6 * right).diff(z), 0)


def planar(x, y, z):
    diff = [a - b for a, b in combinations((y, z, x, 0), 2)]
    return prod(diff) * sum(t * t for t in diff)


def theta():
    data = json.loads((THETA / "theta.json").read_text())
    results = set()
    for row in data["totals"]:
        j = row["y"]
        group = [v for v in data["rows"] if v["y"] == j]
        assert [v["shape"] for v in group] == ["166", "256", "346", "355", "445"]
        # p0=(1,0), p1=(0,1), p2=(2,j)
        R = planar(1, -2, -j)
        weight = 0
        for v in group:
            assert v["planar"] == R
            part = Fraction(v["numerator_mean"]) / (
                v["scalar_denominator"] * v["symmetry"]
            )
            assert part == Fraction(v["weighted"])
            weight += part
        assert weight == Fraction(row["weighted"])
        # Six labelled normal insertions, two per cyclic matrix unit.
        s = sp.symbols("s1:7")
        matrix = sp.Matrix(
            [[0, s[1] + s[4], 0], [0, 0, s[2] + s[5]], [s[0] + s[3], 0, 0]]
        )
        V = sp.Poly(sp.trace(matrix**3) ** 2, *s).coeff_monomial(prod(s))
        assert V == 72 and sp.trace(matrix**2) == 0
        heat = -weight / 4096
        assert heat == Fraction(row["heat"])
        h = heat / (R * int(V))
        assert h == Fraction(data["heat_coefficient"])
        results.add(h)
        print("R", R, "five shapes", weight, "heat", heat, "labelled V", V)
    assert len(results) == 1 and len(data["totals"]) == 2
    return results.pop()


def jacobi(h):
    x, y, z, d, V = sp.symbols("x y z d V")

    def cyclic(m, n):
        return sum(a**m * (b - c) ** n for a, b, c in ((x, y, z), (y, z, x), (z, x, y)))

    R = planar(x, y, z)
    assert sp.expand(cyclic(7, 1) + cyclic(1, 7) - 7 * R) == 0
    assert sp.expand(cyclic(3, 5) + cyclic(5, 3) + R) == 0
    assert h * KERNEL / 7 == Fraction(-323, 675675)
    c = [6**k * d**k / sp.factorial(2 * k + 1) for k in range(5)]
    c[3] += h * KERNEL * V / 7
    for k in range(4):
        tree = sum(
            c[j] * c[k - j] * cyclic(2 * j + 1, 2 * (k - j) + 1) for j in range(k + 1)
        )
        # The unit planar form Ward response is -1/g times the W response.
        graph = -h * KERNEL * V * R if k == 3 else 0
        assert sp.expand(tree + graph) == 0
    assert sp.expand(tree - h * KERNEL * V * R) == 0
    print("x^7", c[3], "Jacobiator / (V R)", h * KERNEL)
    m = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    assert sp.trace(m**2) == 0 and sp.trace(m**3) ** 2 == 9
    sample = tree.subs({x: 1, y: -2, z: -3, d: 0, V: 9})
    assert sample == 9 * 2880 * h * KERNEL
    print("cyclic normal matrix, R 2880, tree", sample, "graph", -sample)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with tempfile.TemporaryDirectory() as folder:
        hessians(Path(folder))
    moyal()
    jacobi(theta())
