"""The complete opposite-source response on the two untouched triangle-core vertices."""
import argparse
from fractions import Fraction
import json

from source_polynomial import evaluate
from weights import CHANNELS, HERE, graph_for


def parity(order):
    return (-1)**sum(i > j for n, i in enumerate(order) for j in order[n+1:])


def check_symmetry():
    graph = graph_for((0, 1, 4))
    edge_id = {tuple(sorted(edge)): i for i, edge in enumerate(graph.edges)}
    result = []
    for vertex_order in ((0, 1, 2, 4, 3, 5, 6, 7), (1, 0, 2, 3, 4, 5, 7, 6),
                         (0, 2, 1, 3, 4, 6, 5, 7)):
        image = [edge_id[tuple(sorted((vertex_order[u], vertex_order[v])))] for u, v in graph.edges]
        if sorted(image) != list(range(13)) or parity(image) != -1:
            raise ArithmeticError("The indicated original edge permutation is not odd.")
        result.append({"vertices": vertex_order, "edges": image})
    return result


def build(threads):
    symmetry = check_symmetry()
    samples = []
    for x, y in ((1, 2), (2, 4), (2, 3)):
        sources = [[0, 0]]*3 + [[x, y], [-x, -y], [1, 0], [0, 1], [-1, -1]]
        value = evaluate("triangle", sources, threads, verbose=True)
        samples.append({"sources": sources, "value": value})
    coefficients = {}
    for label in CHANNELS:
        values = [Fraction(row["value"]["channels"][label]) for row in samples]
        first, second = values[0]/(-2), values[1]/(-16)
        quintic = (second-first)/9
        cubic = first-3*quintic
        if values[2] != -6*(cubic+7*quintic):
            raise ArithmeticError("The third source direction violates the covariant polynomial.")
        coefficients[label] = [str(cubic), str(quintic)]
    return {"odd_automorphisms": symmetry, "cubic_and_quintic": coefficients, "samples": samples}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    result = build(args.threads)
    path = HERE / "triangle_response.json"
    payload = json.dumps(result, indent=2) + "\n"
    if args.write:
        path.write_text(payload)
    elif path.read_text() != payload:
        raise ArithmeticError("The complete opposite-source polynomial changed.")
    print("Cubic and quintic response coefficients:", result["cubic_and_quintic"])
