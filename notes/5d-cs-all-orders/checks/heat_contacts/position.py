"""Symbolic marked Gaussian integrals on both two-loop theta graphs."""

from fractions import Fraction
from itertools import combinations
from math import factorial, prod

from flint import fmpz_mat, fmpz_mpoly_ctx
import sympy as sp

from wick import GRAPHS, choices, inversions


def paths_and_currents(shape, edges, context):
    generators = context.gens()
    zero, one = context.constant(0), context.constant(1)
    weights = [*generators[:2], one - generators[0] - generators[1]]
    sources = [tuple(generators[6 + 2 * v : 8 + 2 * v]) for v in range(5)]
    # Each oriented path uses segment fractions with sum one.
    partial, chain, local = [], [], []
    first, offset = 0, 2
    mean = [[zero, zero] for _ in weights]
    for path, length in enumerate(map(int, shape)):
        independent = generators[offset : offset + length - 1]
        coordinates = [*independent, one - sum(independent, zero)]
        offset += length - 1
        running = [zero, zero]
        for j, x in enumerate(coordinates):
            e = first + j
            if j:
                running = [u + v for u, v in zip(running, sources[edges[e][0]])]
            partial.append(running)
            mean[path] = [a + x * b for a, b in zip(mean[path], running)]
            chain.append(path)
            local.append(x)
        first += length
    voltage = [sources[0][i] + sum((row[i] for row in mean), zero) for i in range(2)]
    currents = [
        [weights[c] * voltage[i] - mean[c][i] + q[i] for i in range(2)]
        for c, q in zip(chain, partial)
    ]
    return weights, chain, local, currents, sources


def audit(shape):
    edges, _ = GRAPHS[shape]
    names = (
        "wA",
        "wB",
        "x1",
        "x2",
        "x3",
        "x4",
        *(f"p{v}{i}" for v in range(5) for i in range(2)),
    )
    context = fmpz_mpoly_ctx.get(names)
    weights, chain, local, y, sources = paths_and_currents(shape, edges, context)
    minors = {}
    for rows in combinations(range(7), 5):
        incidence = [
            [int(v == edges[e][0]) - int(v == edges[e][1]) for v in range(5)]
            for e in rows
        ]
        minors[rows] = int(fmpz_mat(incidence).det())

    def bracket(v, w):
        return sources[v][0] * sources[w][1] - sources[v][1] * sources[w][0]

    target = bracket(1, 2) * bracket(3, 4)
    sign = 1 if shape == "133" else -1
    rows = []
    for mark in range(7):
        total = context.constant(0)
        nonzero = 0
        for spatial in choices(edges, mark):
            keep = [
                tuple(e for e, indices in enumerate(spatial) if i in indices)
                for i in range(3)
            ]
            coefficient = prod(minors[subset] for subset in keep)
            if not coefficient:
                continue
            # Move edge-major spatial forms into coordinate-major order. The
            # latter-to-vertex-major permutation has sign (-1)^(3*10)=+1.
            sequence = [7 * i + e for e, types in enumerate(spatial) for i in types]
            missing = [tuple(e for e in range(7) if e not in subset) for subset in keep]
            interior_parity = sum(i * len(subset) for i, subset in enumerate(missing))
            coefficient *= (-1) ** (inversions(sequence) + interior_parity)
            e, f = missing[0]
            c, d = chain[e], chain[f]
            # Twice the Gaussian moment of the two distinct real edge insertions.
            term = weights[c] * weights[d] - (weights[c] if c == d else 0)
            for i, subset in enumerate(missing[1:]):
                for edge in subset:
                    term *= y[edge][i]
            total += coefficient * term
            nonzero += 1
        c = chain[mark]
        time_over_U = local[mark] * prod(w for j, w in enumerate(weights) if j != c)
        if total != sign * time_over_U * target:
            raise ArithmeticError(
                f"Unintegrated Gaussian residual at {shape}, mark {mark}"
            )
        rows.append(
            {
                "mark": mark,
                "nonzero_incidence_terms": nonzero,
                "final_monomials": len(total),
            }
        )
    lengths = list(map(int, shape))
    exponents = [sp.Rational(7, 2) - k for k in lengths]
    if min(exponents) <= 0 or sum(exponents) != sp.Rational(7, 2):
        raise ArithmeticError("The projective Dirichlet integral does not converge.")
    radial = sp.prod(
        sp.gamma(u) / factorial(k - 1) for u, k in zip(exponents, lengths)
    ) / sp.gamma(sum(exponents))
    # The four holomorphic Gaussian means each supply 4, the real pair supplies 1/2.
    gaussian = sp.Integer(4) ** 4 / (2 * sp.Integer(4) ** 2 * (4 * sp.pi) ** 5)
    physical = sp.simplify(sign * gaussian * radial)
    expected = (Fraction(1, 1280) if shape == "133" else Fraction(-1, 1920)) / sp.pi**4
    if sp.simplify(physical - expected) != 0:
        raise ArithmeticError(
            "The integrated marked scalar has the wrong normalization."
        )
    return {
        "marks": rows,
        "radial_integral": str(radial),
        "raw_coefficient": str(physical),
    }


if __name__ == "__main__":
    for label in ("133", "223"):
        print(label, audit(label), flush=True)
