"""Independent matrix-basis contractions of all five rooted graphs in sl(2) and so(8)."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
import json
from math import factorial

import numpy as np
from sympy import Matrix

from kinematics import HERE, balanced_chart, evaluate_polynomial
from orthogonal import graph_colours as orthogonal_colours
from ward import ORDERINGS, graph_colours


def matrix_units(size, i, j):
    matrix = np.zeros((size, size), dtype=object)
    matrix[i, j] = 1
    return matrix


class MatrixAlgebra:
    def __init__(self, basis):
        self.basis = basis
        self.size = len(basis[0])
        gram = Matrix([[int(np.trace(x @ y)) for y in basis] for x in basis])
        inverse = gram.inv()
        self.dual, self.weights = [], []
        for i in range(len(basis)):
            nz = [(j, Fraction(inverse[i, j])) for j in range(len(basis)) if inverse[i, j]]
            if len(nz) != 1:
                raise ValueError("The two control bases have monomial duality matrices.")
            self.dual.append(nz[0][0])
            self.weights.append(nz[0][1])
        self.structure = []
        self.ad = [dict() for _ in basis]
        for j, x in enumerate(basis):
            for k, y in enumerate(basis):
                bracket = x @ y - y @ x
                for i, z in enumerate(basis):
                    f = int(np.trace(z @ bracket))
                    if f:
                        self.structure.append(((i, j, k), f))
                        self.ad[j].setdefault(k, []).append((self.dual[i], self.weights[i] * f))

    @cache
    def one_loop(self, slots):
        # Fix the first factor by trace cyclicity. The unsymmetrized trace acts
        # on the adjoint basis, using only commutators computed above.
        result = Fraction(0)
        for order in permutations(slots[1:]):
            for i in range(len(self.basis)):
                vector = {i: 1}
                for index in (slots[0], *order):
                    following = defaultdict(Fraction)
                    for j, value in vector.items():
                        for k, factor in self.ad[index].get(j, ()):
                            following[k] += value * factor
                    vector = following
                result += vector.get(i, 0)
        return result / (48 * 6)

    def trace_tensor(self, colours, assignment):
        result = Fraction(0)
        for (rank, faces), coefficient in colours.items():
            value = coefficient * self.size**rank
            for word in faces:
                matrix = self.basis[assignment[word[0]]]
                for label in word[1:]:
                    matrix = matrix @ self.basis[assignment[label]]
                value *= int(np.trace(matrix))
            result += value
        return result

    def contraction(self, graph, assignment):
        edges, outgoing = graph["edges"], graph["output_vertices"]
        words = []
        for v in range(5):
            incoming = [(e, 1) for e, (_, head) in enumerate(edges) if head == v]
            output = [(len(edges) + outgoing.index(v), 0)] if v in outgoing else []
            tail = [(e, 0) for e, (u, _) in enumerate(edges) if u == v]
            words.append(tuple(incoming + output + tail))
        fixed = {len(edges) + i: assignment[i] for i in range(len(outgoing))}

        @cache
        def candidates(indices):
            return [
                (triple, factor)
                for triple, factor in self.structure
                if all(a is None or a == b for a, b in zip(indices, triple))
            ]

        def close(remaining, assigned, weight):
            if not remaining:
                slots = [
                    self.dual[assigned[e]] if sign == 1 else assigned[e]
                    for e, sign in graph["signed_spokes"]
                ]
                slots.extend(assignment[len(outgoing) :])
                return weight * self.one_loop(tuple(sorted(slots)))
            v = max(remaining, key=lambda vertex: sum(e in assigned for e, _ in words[vertex]))
            indices = tuple(
                None if e not in assigned else self.dual[assigned[e]] if side else assigned[e]
                for e, side in words[v]
            )
            total = Fraction(0)
            for triple, factor in candidates(indices):
                found = assigned.copy()
                value = weight * factor
                for (e, side), label in zip(words[v], triple):
                    if e not in found:
                        found[e] = self.dual[label] if side else label
                        value *= self.weights[found[e]]
                total += close(remaining - {v}, found, value)
            return total

        return close(set(range(5)), fixed, Fraction(1))


def verify(label, algebra, colours, generators, graphs, momenta):
    rows = []
    for graph in graphs:
        formal = colours(graph)
        cache_colour = {}
        coefficient = Fraction(0)
        values = list(map(Fraction, graph["coefficients"]))
        for order, sign in ORDERINGS:
            assignment = tuple(generators[i] for i in order)
            if assignment not in cache_colour:
                exact = algebra.contraction(graph, assignment)
                if exact != algebra.trace_tensor(formal, assignment):
                    raise ArithmeticError(
                        f"{label}: direct structure tensor contraction failed at {assignment}"
                    )
                cache_colour[assignment] = exact
            coefficient += (
                sign * cache_colour[assignment] * evaluate_polynomial(values, [momenta[i] for i in order])
            )
        degree = len(graph["signed_spokes"])
        coefficient *= Fraction(
            -graph["wick_sign"] * (-1) ** (degree * (degree - 1) // 2),
            graph["rooted_aut"] * factorial(4 - degree),
        )
        rows.append(
            {
                "theta": graph["theta"],
                "root_orbit": graph["root_orbit"],
                "distinct_colour_assignments": len(cache_colour),
                "coefficient": str(coefficient),
            }
        )
    total = sum(Fraction(r["coefficient"]) for r in rows)
    if not total:
        raise ArithmeticError(f"{label}: chosen five-point matrix element is zero")
    return {"generators": generators, "rows": rows, "sum": str(total)}


def build():
    graphs = json.loads((HERE / "kinematics.json").read_text())["rooted_graphs"]
    mom = balanced_chart((1, 2, 3))
    h = matrix_units(2, 0, 0) - matrix_units(2, 1, 1)
    sl = MatrixAlgebra([h, matrix_units(2, 0, 1), matrix_units(2, 1, 0)])
    pairs = list(combinations(range(8), 2))
    so = MatrixAlgebra([matrix_units(8, i, j) - matrix_units(8, j, i) for i, j in pairs])
    orthogonal = [pairs.index(pair) for pair in [(0, 1), (1, 2), (0, 2), (3, 4), (3, 4)]]
    return {
        "momenta": mom,
        "sl2": verify("sl2", sl, graph_colours, [1, 2, 0, 0, 0], graphs, mom),
        "so8": verify("so8", so, orthogonal_colours, orthogonal, graphs, mom),
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    values = build()
    print("sl2:", values["sl2"]["sum"], "so8:", values["so8"]["sum"])
    text = json.dumps(values, indent=2) + "\n"
    path = HERE / "matrix_controls.json"
    if args.write:
        path.write_text(text)
    elif path.read_text() != text:
        raise ArithmeticError("The five-point matrix elements changed.")
