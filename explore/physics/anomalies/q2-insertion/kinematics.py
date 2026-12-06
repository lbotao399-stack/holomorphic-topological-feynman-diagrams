"""Integrate the one-loop determinant at every rooted two-loop theta graph."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
import sys

import networkx as nx
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(path for path in HERE.parents if (path / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "explore/six-d-Q3"))
from htk import Graph, sp_reduce  # noqa: E402 (repository-local packages)
from wick_weights import wick_sign  # noqa: E402

POWERS = tuple(p for p in product(range(4), repeat=3) if sum(p) <= 3)
THETAS = {
    "133": [(0, 5), (0, 1), (1, 2), (2, 5), (0, 3), (3, 4), (4, 5)],
    "223": [(0, 1), (1, 5), (0, 2), (2, 5), (0, 3), (3, 4), (4, 5)],
}


def rooted_classes():
    """Retain all root orbits, including those with a cycle away from the root."""
    for name, edges in THETAS.items():
        graph = nx.Graph(edges)
        automorphisms = list(nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter())
        for root in sorted(graph):
            orbit = {a[root] for a in automorphisms}
            if root != min(orbit):
                continue
            order = [v for v in sorted(graph) if v != root] + [root]
            labelled = [(order.index(i), order.index(j)) for i, j in edges]
            yield name, sorted(orbit), labelled, len(automorphisms) // len(orbit)


def determinant(first, second, third):
    return (
        first[0] * (second[1] * third[2] - second[2] * third[1])
        + first[1] * (second[2] * third[0] - second[0] * third[2])
        + first[2] * (second[0] * third[1] - second[1] * third[0])
    )


def balanced_chart(point):
    first = [(1, 0, 0), (0, 1, 0), (0, 0, 1), tuple(point)]
    return first + [tuple(-sum(column) for column in zip(*first))]


def outputs_and_spokes(edges):
    outputs = [v for v in range(5) if sum(v in edge for edge in edges) == 2]
    spokes = [(e, 1 if head == 5 else -1) for e, (tail, head) in enumerate(edges) if 5 in (tail, head)]
    return outputs, spokes


def integral(reduction, momenta, check=0):
    """The insertion has three differentiated slots and one undifferentiated slot."""
    outputs, spokes = outputs_and_spokes(reduction.G.edges)
    sources = {v: momenta[i] for i, v in enumerate(outputs)}

    def insertion(currents):
        incoming = [[sign * component for component in currents[e]] for e, sign in spokes]
        slots = incoming + list(momenta[len(outputs) :])
        return determinant(*slots[:3])

    return reduction.integrate(sources, insertion=insertion, check=check)


def evaluate_polynomial(coefficients, momenta):
    minors = [determinant(*(momenta[i] for i in selected)) for selected in combinations(range(4), 3)]
    base, w, minus_v, u = minors
    return sum(
        c * base ** (3 - i - j - k) * u**i * (-minus_v) ** j * w**k
        for c, (i, j, k) in zip(coefficients, POWERS)
    )


def build():
    interpolation = sp.Matrix([[u**i * v**j * w**k for i, j, k in POWERS] for u, v, w in POWERS])
    inverse = interpolation.inv()
    probes = [
        [(2, 1, 0), (1, -1, 2), (0, 3, 1), (2, -2, 1), (-5, -1, -4)],
        [(1, 0, 0), (0, 1, 0), (1, 2, 0), (1, 0, 3), (-3, -3, -3)],
    ]
    records = []
    for name, orbit, edges, aut in rooted_classes():
        reduction = sp_reduce(Graph(6, edges), D=3)
        values = [integral(reduction, balanced_chart(point)) for point in POWERS]
        coefficients = list(map(Fraction, inverse * sp.Matrix(values)))
        controls = []
        for momenta in probes:
            assert all(sum(column) == 0 for column in zip(*momenta))
            direct = integral(reduction, momenta, check=2)
            if direct != evaluate_polynomial(coefficients, momenta):
                raise ArithmeticError("The direct insertion disagrees with its determinant polynomial.")
            controls.append(str(direct))
        outputs, spokes = outputs_and_spokes(edges)
        records.append(
            {
                "theta": name,
                "root_orbit": orbit,
                "rooted_aut": aut,
                "edges": edges,
                "output_vertices": outputs,
                "signed_spokes": spokes,
                "wick_sign": wick_sign(edges, 5),
                "coefficients": list(map(str, coefficients)),
                "control_values": controls,
            }
        )
        print(name, orbit, "nonzero terms", sum(bool(c) for c in coefficients), flush=True)
    return {"powers": POWERS, "control_momenta": probes, "rooted_graphs": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(build(), indent=2) + "\n"
    path = HERE / "kinematics.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise ArithmeticError("The rooted insertion integrals changed.")
