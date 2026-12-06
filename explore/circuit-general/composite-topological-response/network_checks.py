"""Compare partial network integrals with the full original polynomial and both orders of integration."""

from argparse import ArgumentParser
from pathlib import Path
import json

import sympy as sp

from network_fibre import NetworkFibre
from partial_integral import specialize
from response import scalar
from two_resistances import scalar_integral
from htk.graph import Graph, polygon
from htk.topological_polynomial import BulkPolynomial


HERE = Path(__file__).resolve().parent


def original_comparison(fibre, original, word):
    """Cross-multiply the full polynomials, including every half-integer power."""
    numerator, factors = fibre.integrand(word)
    reference, power = original.inserted(word)

    def restrict(polynomial):
        return fibre.context.from_dict(
            {a: scalar(c) for a, c in specialize(polynomial, fibre.times).items()}
        )

    tree = restrict(original.U)
    if tree != fibre.columns["tree",]:
        raise ArithmeticError("The response changed the Kirchhoff polynomial.")
    ref = restrict(reference)
    denominator, exponent = factors[0]
    if (
        len(factors) != 1
        or denominator != tree
        or power < exponent
        or (power - exponent).denominator != 1
        or numerator * tree ** int(power - exponent) != ref
    ):
        raise ArithmeticError("The complete original local density differs.")
    return len(ref)


def compute(name, graph, sources, interior, groups, times, topological):
    fibre = NetworkFibre(graph, sources, interior, times, groups=groups, T=topological)
    joint = NetworkFibre(graph, sources, interior, times, T=topological)
    original = BulkPolynomial(graph, sources, T=topological)
    results = []
    words = [(), ((0, 0),), ((0, 0), (graph.ne - 1, len(sources[0]) - 1))]
    for word in words:
        if joint.integrand(word) != fibre.integrand(word):
            raise ArithmeticError(
                "Separate terminal responses change the local integrand."
            )
        size = original_comparison(fibre, original, word)
        forward = scalar_integral(fibre, word, first=0)
        reverse = scalar_integral(fibre, word, first=1)
        if sp.simplify(forward - reverse) != 0:
            raise ArithmeticError("The two orders of local integration disagree.")
        series = fibre.integral(word)
        enclosure = series.enclosure(5)
        if not (sp.Rational(enclosure.lower) < forward < sp.Rational(enclosure.upper)):
            raise ArithmeticError(
                "The separate sector series excludes the exact value."
            )
        results.append(
            {
                "word": [list(slot) for slot in word],
                "original_numerator_terms": size,
                "integral": str(forward),
                "orders_checked": 2,
                "sectors": series.sectors,
            }
        )
    return {
        "graph": name,
        "edges": graph.edges,
        "sources_without_ground": sources,
        "interior": interior,
        "groups": groups,
        "times": times,
        "results": results,
    }


def run():
    stars = Graph(5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3)])
    complete = Graph(6, [(i, j) for i in range(3) for j in (3, 4, 5)])
    records = [
        compute(
            "two sourced stars",
            stars,
            [[2, 1], [-1, 3], [1, -2], [3, 2]],
            (0, 1),
            ((0,), (1,)),
            (None, 1, 1, None, 1, 1, 1),
            0,
        ),
        compute(
            "K3,3",
            complete,
            [[1], [2], [0], [3], [0]],
            (0, 1, 3),
            None,
            (1, None, 1, 1, None, 1, 1, 1, 1),
            1,
        ),
    ]
    # Exercise a non-final omitted edge and a non-unit projective scale.
    times = (2, 3, 5, 7, 11, None, None)
    fibre = NetworkFibre(stars, records[0]["sources_without_ground"], (0, 1), times)
    original = BulkPolynomial(stars, records[0]["sources_without_ground"], T=0)
    original_comparison(fibre, original, ((5, 1), (0, 0)))
    # An odd Gaussian moment and the exterior square of the topological form.
    for graph, sources, dimension in (
        (polygon(3), [[1], [2]], 1),
        (polygon(4), [[1], [2], [3]], 2),
    ):
        fibre = NetworkFibre(
            graph, sources, (0,), (None,) * (graph.ne - 1) + (1,), T=dimension
        )
        zero = fibre.integral(((0, 0),)).enclosure(0)
        if zero.lower != 0 or zero.upper != 0:
            raise ArithmeticError(
                "A pointwise vanishing form acquired a local integral."
            )
    return records


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    path = HERE / "network_integrals.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise ArithmeticError("A complete two-resistance integral changed.")
    print(
        "Six original two-resistance integrals agree in both orders and with all six sectors."
    )
