"""Integrate a complete nineteen-edge six-loop kernel in three complex dimensions."""

from argparse import ArgumentParser
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

from geometry import (CHANNELS, CORE_SELECTED, HERE, SHAPE, SELECTED, child_graph,
                      ROOT, lifted_sources, orientation, parent_graph)

sys.path.insert(0, str(HERE.parent / "series-fibres"))
from core_numerator import CorePolynomial, certified_core_numerator, integrate_core
from htk.series import SeriesReduction
from reciprocal import integer_certificate, reciprocal_plan

PARENT_FIXTURE = HERE.parent / "series-fibres/six_loop_k5_three_edge_path.json"
NUMERATOR = HERE / "parent_numerator.txt.gz"
CERTIFICATE = HERE / "fixture.json"


def original_sources():
    return json.loads(PARENT_FIXTURE.read_text())["full_balanced_sources"]


def read_numerator():
    record = json.loads(CERTIFICATE.read_text())
    payload = gzip.decompress(NUMERATOR.read_bytes())
    if sha256(payload).hexdigest() != record["parent_numerator"]["integer_coefficient_sha256"]:
        raise ArithmeticError("The complete parent numerator checksum changed")
    reduction = SeriesReduction(parent_graph(), original_sources())
    plan, bounds = reciprocal_plan(reduction), integer_certificate(reduction)
    integers = list(map(int, payload.splitlines()))
    if len(integers) != plan.lower_set.M or max(map(abs, integers)) > bounds["coefficient_bound"]:
        raise ArithmeticError("The saved polynomial violates its exact support or coefficient bound")
    powers = plan.period_powers(plan.exponents())
    return CorePolynomial(tuple(plan.core_edges), 8, powers, integers,
                          bounds["denominator"], record["parent_numerator"])


def calculate(polynomial):
    if polynomial.q != 8 or tuple(polynomial.edges) != tuple(combinations(range(5), 2)):
        raise ArithmeticError("The original complete-graph edge order changed")
    parent, parent_check = integrate_core(polynomial)
    historical = json.loads(PARENT_FIXTURE.read_text())
    expected = {key: Fraction(value) for key, value in historical["exact_value"].items()}
    if parent != expected:
        raise ArithmeticError("Independent complete-numerator integration changed the parent kernel")
    if polynomial.certificate["integer_coefficient_sha256"] != historical["polynomial_certificate"]["integer_coefficient_sha256"]:
        raise ArithmeticError("The reconstructed complete parent numerator changed")
    # The six selected original edges are unsplit in the parent. Their times
    # are therefore the corresponding core resistances, with no extra fraction.
    shift = np.array([int(index in CORE_SELECTED) for index in range(10)])
    child = CorePolynomial(polynomial.edges, 9, polynomial.powers + shift,
                           polynomial.integers, polynomial.denominator, polynomial.certificate)
    nonzero = np.array([bool(value) for value in child.integers])
    powers = child.powers[nonzero]
    if np.any(powers < 1) or np.any(powers > 8) or np.any(powers.sum(axis=1) != 54):
        raise ArithmeticError("Invalid scalar powers in the child numerator")
    margins = {}
    for size, threshold in ((3, 9), (4, 27)):
        smallest = min(int(powers[:, [j for j, (u, v) in enumerate(child.edges)
                                      if u in vertices and v in vertices]].sum(axis=1).min())
                       for vertices in combinations(range(5), size))
        if smallest <= threshold:
            raise ArithmeticError("A child scalar monomial is not strictly convergent")
        margins[str(size)] = smallest - threshold
    result, integration = integrate_core(child)
    result = {key: orientation() * value for key, value in result.items()}
    for metadata in (parent_check, integration):
        metadata["file"] = str(Path(metadata["file"]).relative_to(ROOT))
    proof = dict(polynomial.certificate)
    proof.pop("elapsed_seconds", None)
    return dict(
        schema="six-loop-three-complex-coordinates-v1",
        parent_shape=SHAPE,
        original_parent_edges=parent_graph().edges,
        original_parent_sources=original_sources(),
        selected_original_edges=SELECTED,
        selected_core_edges=CORE_SELECTED,
        oriented_cycle_minor=orientation(),
        original_child_edges=child_graph().edges,
        original_child_sources=[[str(value) for value in row] for row in lifted_sources(original_sources())],
        holomorphic_dimension=3,
        topological_dimension=0,
        loop_number=6,
        parent_value={key: str(parent.get(key, 0)) for key in CHANNELS},
        child_value={key: str(result.get(key, 0)) for key in CHANNELS},
        child_nonzero_enclosure=enclosure(result),
        strict_scalar_convergence=dict(nonzero_terms=len(powers), triangle_margin=margins["3"],
                                       four_vertex_margin=margins["4"]),
        original_source_vertices=14,
        original_edge_count=19,
        remaining_projective_integrals=0,
        parent_numerator=proof,
        parent_integration=parent_check,
        child_integration=integration,
    )


def enclosure(channels):
    """An exact interval from positive zeta series and integral-test tails."""
    cutoff = 128
    lower = upper = channels.get("1", Fraction(0))
    for channel, power in (("z3", 3), ("z5", 5)):
        coefficient = channels.get(channel, Fraction(0))
        subtotal = sum((Fraction(1, j**power) for j in range(1, cutoff + 1)), Fraction(0))
        low = subtotal + Fraction(1, (power - 1) * (cutoff + 1)**(power - 1))
        high = subtotal + Fraction(1, (power - 1) * cutoff**(power - 1))
        lower += coefficient * (low if coefficient >= 0 else high)
        upper += coefficient * (high if coefficient >= 0 else low)
    scale = 10**12
    rounded = [Fraction((lower.numerator * scale) // lower.denominator, scale),
               Fraction(-((-upper.numerator * scale) // upper.denominator), scale)]
    if rounded[0] * rounded[1] <= 0 or rounded[0] > rounded[1]:
        raise ArithmeticError("The exact interval did not separate the kernel from zero")
    return dict(cutoff=cutoff, lower=str(rounded[0]), upper=str(rounded[1]))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--checkpoint", type=Path)
    args = parser.parse_args()
    if args.write and not args.recompute:
        parser.error("Writing requires a complete certified numerator reconstruction")
    if args.recompute:
        polynomial = certified_core_numerator(SeriesReduction(parent_graph(), original_sources()),
                                              checkpoint_dir=args.checkpoint, threads=args.threads)
    else:
        polynomial = read_numerator()
    result = calculate(polynomial)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.write:
        payload = "".join(f"{value}\n" for value in polynomial.integers).encode()
        NUMERATOR.write_bytes(gzip.compress(payload, mtime=0))
        CERTIFICATE.write_text(encoded)
    elif json.loads(CERTIFICATE.read_text()) != json.loads(encoded):
        raise ArithmeticError("The full six-loop child certificate changed")
    print(json.dumps(result["child_value"], indent=2), flush=True)
    print("All nineteen original edges and fourteen source vectors retained; no remaining integral.")


if __name__ == "__main__":
    main()
