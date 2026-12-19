"""Face-by-face verification of the physical-space heat normalization.

The direct side takes determinants of the original edge differentials
in edge order. It uses Gaussian moments in vertex coordinates. No cycles,
Kirchhoff polynomials or complementary determinants enter this side.
"""

from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path
from random import Random
import sys

from flint import fmpz_mat
import sympy as sp

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
from htk import brute  # noqa: E402
from htk.graph import Graph, theta  # noqa: E402


def covariance_rays(matrix):
    """matrix = sum weight * column * column^T with integral columns."""
    lower, diagonal = matrix.LDLdecomposition(hermitian=False)
    result = []
    for j in range(matrix.rows):
        denom = lcm(*(int(a.q) for a in lower[:, j]))
        column = [int(a * denom) for a in lower[:, j]]
        result.append((column, Fraction(diagonal[j, j]) / denom**2))
    check = sum(
        (sp.Matrix(v) * sp.Matrix(v).T * d for v, d in result), sp.zeros(matrix.rows)
    )
    assert check == matrix
    return result


def gauss(poly, rays, n):
    """Exact quadratic or quartic moment using diagonal Gaussian coordinates."""
    values = [poly(v) for v, _ in rays]
    if n == 2:
        return sum(d * p for (_, d), p in zip(rays, values, strict=True))
    if n != 4:
        raise ValueError("finite check covers n=2,4")
    total = 3 * sum(d * d * p for (_, d), p in zip(rays, values, strict=True))
    for i, j in combinations(range(len(rays)), 2):
        v, d = rays[i]
        w, f = rays[j]
        plus = poly([a + b for a, b in zip(v, w, strict=True)])
        minus = poly([a - b for a, b in zip(v, w, strict=True)])
        total += d * f * ((plus + minus) / 2 - values[i] - values[j])
    return total


def physical_face(g, h, t, potentials, mark):
    n = g.loops
    size = g.ne * (h + 1)
    # Columns are dt in edge order, with mark omitted, then dX in
    # vertex order, tau first. Multiply each dt column by the same factor.
    scale = 2 * lcm(*t)
    matrix = fmpz_mat(size, size)
    variable = []
    for e, (v, w) in enumerate(g.edges):
        for i in range(h + 1):
            row = (h + 1) * e + i
            if v != g.root:
                matrix[row, g.ne - 1 + (h + 1) * v + i] = 1
            if w != g.root:
                matrix[row, g.ne - 1 + (h + 1) * w + i] = -1
            if e == mark:
                continue
            col = e - (e > mark)
            if i == 0:
                variable.append((row, col, v, w, scale // (2 * t[e])))
            else:
                matrix[row, col] = (
                    -4 * (scale // t[e]) * (potentials[v][i - 1] - potentials[w][i - 1])
                )

    def determinant(vertex_values):
        tau = vertex_values + [0]
        for row, col, v, w, coeff in variable:
            matrix[row, col] = -coeff * (tau[v] - tau[w])
        return Fraction(int(matrix.det()), scale ** (g.ne - 1))

    assert n * (h + 1) == g.ne - 1
    return determinant


def check(g, h, seed):
    n = g.loops
    m = g.nv - 1
    assert g.tight(h + 1)
    rng = Random(seed)
    t = [rng.choice([1, 2, 3]) for _ in g.edges]
    b = sp.Matrix([[int(i == v) - int(i == w) for i in range(m)] for v, w in g.edges])
    lap = b.T * sp.diag(*[1 / sp.Integer(s) for s in t]) * b
    rays = covariance_rays(2 * lap.inv())
    potentials = [[rng.randint(-3, 3) for _ in range(h)] for _ in range(m)] + [[0] * h]
    sources = [
        [Fraction(z) for z in row]
        for row in (lap * sp.Matrix(potentials[:-1])).tolist()
    ]
    # Factor out the same radical sqrt(det(lap) * product(t)) on both sides.
    volume = Fraction(lap.det()) * sp.prod(t)
    reduced = brute.density(g, t, sources, T=1, check_basic=True)
    assert reduced.radicand == volume and reduced.coeff != 0
    ratios = set()
    for j in range(g.ne):
        direct = gauss(physical_face(g, h, t, potentials, j), rays, n)
        direct /= (-1) ** j * t[j] * volume**h
        # Remaining measure: v_H^(-n) (4 pi)^(-(2H+1)n/2).
        # v_H = 2^H for even H and i 2^H for odd H.
        direct *= Fraction((-1) ** ((h % 2) * (n // 2)), 2 ** (h * n + (2 * h + 1) * n))
        ratios.add(direct / reduced.coeff)
    expected = Fraction((-1) ** ((h * (h - 1) // 2) * (n // 2)), 2 ** ((h + 1) * n))
    assert ratios == {expected}, (g.name, ratios, expected)
    print(
        g.name,
        "H",
        h,
        "loops",
        n,
        "faces",
        g.ne,
        "ratio after removing pi power",
        expected,
        flush=True,
    )


def subdivide(name, edges, counts):
    extra = 6
    final = []
    for (v, w), count in zip(edges, counts, strict=True):
        path = [v, *range(extra, extra + count), w]
        final.extend(zip(path, path[1:]))
        extra += count
    return Graph(extra, final, name)


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    for h in (1, 2, 3, 4, 5, 6):
        g, _ = theta(1, h + 1, h + 1)
        check(g, h, 100 + h)
    # The two subdivisions in subject/physics/ninedim/nd_hbar4.log.
    check(
        subdivide(
            "K33",
            [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5)],
            [0, 0, 0, 0, 0, 2, 3, 3, 4],
        ),
        4,
        1010,
    )
    check(
        subdivide(
            "prism",
            [(0, 1), (0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (3, 5), (4, 5)],
            [0, 0, 0, 3, 0, 0, 2, 3, 4],
        ),
        4,
        1033,
    )


if __name__ == "__main__":
    main()
