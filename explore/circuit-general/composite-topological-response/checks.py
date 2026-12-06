"""Rebuild the integrated K3,3 response and check every original source coefficient."""

from argparse import ArgumentParser
from fractions import Fraction
import json
import sys

from response import FourLoopResponse, HERE, scalar
from verify import (
    COMPLETION,
    Integration,
    digest,
    evaluate_answer,
    solve_complete_source_polynomial,
)
from htk import brute
from htk.topological_polynomial import BulkPolynomial
from flint import fmpq_mat

sys.path.insert(0, str(COMPLETION))
import source_covariance


def direct_blocks(response, times):
    """Compare the split covariance with the original grounded Green matrix."""
    graph = response.graph
    g = [1 / Fraction(t) for t in times]
    weighted = fmpq_mat(graph.ne, graph.ne)
    for e, v in enumerate(g):
        weighted[e, e] = scalar(v)
    incidence = fmpq_mat(graph.incidence())
    current = weighted * incidence
    laplacian = incidence.transpose() * current
    reference = current * laplacian.inv()
    partition, source, outer, inner = response.blocks.evaluate(g)
    if (
        partition != laplacian.det()
        or source != reference
        or outer + inner != reference * current.transpose()
    ):
        raise ArithmeticError(
            "The complete source or Gaussian response differs from the original network."
        )


def check_interiors():
    times = (1, 2, 1, 1, 1, 1, 1, 1, 1)
    sources = (1, 2, 0, 3, 0)
    full = []
    records = []
    for inside in ((0, 1, 3), (0, 1, 2), (0, 3), (0, 1, 3, 4)):
        response = FourLoopResponse("K33", inside)
        direct_blocks(response, times)
        direct_blocks(response, range(1, 10))
        u, terms = response.contact_orders(times, sources)
        expected = brute.density(
            response.graph, times, [[v] for v in sources], T=1, check_basic=True
        )
        if sum(terms) != expected.coeff or u != expected.radicand:
            raise ArithmeticError(
                "The three contact orders disagree with the original Pfaffian."
            )
        if inside == (0, 1, 3) and (not all(terms) or not sum(terms)):
            raise ArithmeticError(
                "The connected three-terminal control lost a Wick order."
            )
        full.append(
            [response.U, response.current_coefficients, response.covariance_numerators]
        )
        records.append(
            {
                "interior": list(inside),
                "times": list(times),
                "sources": list(sources),
                "U": str(u),
                "orders_zero_one_two": list(map(str, terms)),
                "total_times_sqrt_U": str(sum(terms)),
            }
        )
    if any(row != full[0] for row in full[1:]):
        raise ArithmeticError(
            "Changing the eliminated set changes a complete response polynomial."
        )
    return records


def build():
    response = FourLoopResponse("K33", (0, 1, 3))
    controls = check_interiors()
    plan = json.loads((COMPLETION / "K33_source_covariance.json").read_text())
    system, _, _ = source_covariance.generate_constraints("K33")
    basis = [
        [[int(k), str(v)] for k, v in sorted(row.items())] for row in system.basis()
    ]
    if (len(system.pivots), system.columns) != (1199, 1204) or basis != plan["basis"]:
        raise ArithmeticError("The complete source covariance constraints changed.")
    integrator = Integration(response)
    samples = []
    for point in plan["samples"]:
        sources = point["sources"]
        density = response.density(sources)
        targets = integrator.all_currents(density)
        samples.append({"source": sources, "targets": targets})
    outputs, rank = solve_complete_source_polynomial(plan, samples)
    extra = []
    for sources in ((1, 2, 3, 4, 5), (1, 0, -1, 1, 0)):
        density = response.density(sources)
        reference = BulkPolynomial(response.graph, [[x] for x in sources], H=1, T=1)
        if (
            density.power != reference.power
            or density.numerator.to_dict() != reference.numerator.to_dict()
            or any(
                a.to_dict() != b[0].to_dict()
                for a, b in zip(density.currents, reference.current_numerators)
            )
        ):
            raise ArithmeticError(
                "A full original-edge numerator differs from the independently formed Pfaffian."
            )
        targets = integrator.all_currents(density)
        if [t["value"] for t in targets] != evaluate_answer(outputs, sources):
            raise ArithmeticError(
                "The independently integrated extra source differs from the fitted polynomial."
            )
        extra.append({"source": list(sources), "targets": targets})
    path = COMPLETION / "K33_complete_polynomials.json"
    if outputs != json.loads(path.read_text())["bare_and_all_nine_current_polynomials"]:
        raise ArithmeticError("An integrated original source coefficient changed.")

    def record(sample):
        return {
            "sources": sample["source"],
            "target_sha256": digest(sample["targets"]),
            "targets": [
                {
                    "pole": t["pole"],
                    "orbits": len(t["scalar_orbits"]),
                    "numerator": t["complete_numerator"],
                    "value": t["value"],
                }
                for t in sample["targets"]
            ],
        }

    return {
        "edges": list(map(list, response.edges)),
        "interior": list(response.interior),
        "interior_controls": controls,
        "conductance_nodes": 2**response.graph.ne,
        "all_source_coefficients": system.columns,
        "constraint_rank": len(system.pivots),
        "integrated_rank": rank,
        "polynomial_sha256": digest(outputs),
        "nonzero_channel_entries": [len(polynomial) for polynomial in outputs],
        "samples": [record(row) for row in samples],
        "extra": [record(row) for row in extra],
        "convergent_scalar_orbits": len(integrator.convergence_checks),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = build()
    path = HERE / "integrated.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    elif json.loads(path.read_text()) != data:
        raise ArithmeticError("The complete sourced K3,3 integration record changed.")
    print(
        "50 integrated outputs, 1204 original source coefficients,",
        data["convergent_scalar_orbits"],
        "strict scalar orbits; all contact orders reconstructed.",
    )
